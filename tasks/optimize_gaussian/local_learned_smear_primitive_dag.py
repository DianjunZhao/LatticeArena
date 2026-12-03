"""Pointwise primitive-DAG error trace for the D11 odd shared-root QKQ branch."""
from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_clenshaw import bernstein_sqrt_chebyshev_coefficients
from .local_learned_smear_fixed_neumann import apply_sqrt_u_fixed_neumann
from .local_learned_smear_macro_error_ledger import (
    METHODS,
    _apply_sparse,
    _canonical_sha256,
    _exact_identity_y,
    _exact_p_branches,
    _exact_vector,
    _identity_sparse,
    _method_coefficients,
    _normal_rhs,
    _qtext,
    _sha256,
    _sparse_add,
    _sparse_matmul,
    _sparse_poly,
    _sparse_scale,
    _sparse_sha256,
    _sqrt_upper,
    _vector_add,
    _vector_norm_squared,
    _vector_sub,
)
from .local_learned_smear_odd_factorization import apply_sqrt_u_bernstein_clenshaw
from .local_learned_smear_subnormal_domain_diagnostic import _identity_fixture
from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH,
    NCOLOR,
    _matrix_free_y,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_primitive_dag_20261203_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_subnormal_domain_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_diagnostic.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_primitive_dag.py",
)

ExactVector = list[tuple[Fraction, Fraction]]
Sparse = list[dict[int, Fraction]]


def _array_sha256(value: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()


def _vector_sha256(value: ExactVector) -> str:
    return _canonical_sha256([[_qtext(real), _qtext(imag)] for real, imag in value])


def _matrix_diag(values: list[Fraction]) -> Sparse:
    return [{index: value} for index, value in enumerate(values) if value]


@dataclass
class Node:
    node_id: str
    name: str
    actual: np.ndarray
    exact_actual: ExactVector
    residual: ExactVector
    contributions: dict[str, ExactVector]


class _Recorder:
    """Record a linear DAG and propagate each local exact vector residual once."""

    def __init__(self, exact_y: Sparse, exact_y_hash: str, callback: Callable[[np.ndarray], np.ndarray]):
        self.exact_y = exact_y
        self.exact_y_hash = exact_y_hash
        self.callback = callback
        self.nodes: list[Node] = []
        self.records: list[dict[str, Any]] = []
        self.y_calls = 0
        self._by_id: dict[str, Node] = {}
        self._dimension = len(exact_y)
        self._identity = _identity_sparse(self._dimension)

    def _apply_map(self, kind: str, parameter: Any, vector: ExactVector) -> ExactVector:
        if kind == "I":
            return vector
        if kind == "Y":
            return _apply_sparse(self.exact_y, vector)
        if kind == "scale":
            factor = Fraction(parameter)
            return [(factor * real, factor * imag) for real, imag in vector]
        if kind == "diag":
            diagonal = parameter
            if len(diagonal) != len(vector):
                raise ValueError("diagonal map and vector dimensions disagree")
            return [(weight * real, weight * imag)
                    for weight, (real, imag) in zip(diagonal, vector)]
        raise ValueError(f"unsupported exact DAG map {kind}")

    def input(self, value: np.ndarray, name: str, value_hash: str) -> Node:
        actual = np.asarray(value)
        if actual.ndim not in (1, 2) or not np.isfinite(actual).all():
            raise ValueError("DAG input must be finite and vector shaped")
        exact = _exact_vector(actual)
        zero: ExactVector = [(Fraction(0), Fraction(0)) for _ in exact]
        return self._record(
            name=name, actual=actual, terms=(), operator={
                "kind": "named_input", "name": name, "dtype": str(actual.dtype),
                "shape": list(actual.shape),
                "layout": "flattened site-major then color; one RHS",
            },
            residual_override=zero, contributions_override={}, input_hash=value_hash,
        )

    def zero_like(self, value: np.ndarray, name: str) -> Node:
        actual = np.zeros_like(value, dtype=np.result_type(value.dtype, np.complex128))
        zero: ExactVector = [(Fraction(0), Fraction(0)) for _ in _exact_vector(actual)]
        return self._record(
            name=name, actual=actual, terms=(), operator={"kind": "exact_zero"},
            residual_override=zero, contributions_override={},
        )

    def _record(
        self,
        *,
        name: str,
        actual: np.ndarray,
        terms: tuple[tuple[Node, str, Any], ...],
        operator: dict[str, Any],
        residual_override: ExactVector | None = None,
        contributions_override: dict[str, ExactVector] | None = None,
        input_hash: str | None = None,
    ) -> Node:
        output = np.asarray(actual)
        if output.ndim not in (1, 2) or not np.isfinite(output).all():
            raise ValueError(f"non-finite or malformed primitive output at {name}")
        node_id = f"n{len(self.nodes):04d}"
        exact_output = _exact_vector(output)
        ideal: ExactVector = [(Fraction(0), Fraction(0)) for _ in exact_output]
        if residual_override is None:
            for parent, kind, parameter in terms:
                mapped = self._apply_map(kind, parameter, parent.exact_actual)
                ideal = _vector_add(ideal, mapped)
            residual = _vector_sub(exact_output, ideal)
            contributions: dict[str, ExactVector] = {}
            for parent, kind, parameter in terms:
                for origin, vector in parent.contributions.items():
                    mapped = self._apply_map(kind, parameter, vector)
                    contributions[origin] = (
                        _vector_add(contributions[origin], mapped)
                        if origin in contributions else mapped
                    )
            contributions[node_id] = residual
        else:
            residual = residual_override
            contributions = contributions_override or {}
        self.nodes.append(Node(node_id, name, output, exact_output, residual, contributions))
        self._by_id[node_id] = self.nodes[-1]
        serialized_operator = dict(operator)
        operator_hash = _canonical_sha256(serialized_operator)
        self.records.append({
            "step": len(self.records), "node_id": node_id, "name": name,
            "parents": [parent.node_id for parent, _, _ in terms],
            "parent_output_sha256": [
                _array_sha256(parent.actual) for parent, _, _ in terms
            ],
            "input_sha256": input_hash,
            "output_sha256": _array_sha256(output),
            "operator": serialized_operator,
            "operator_sha256": operator_hash,
            "local_residual_norm_squared_exact": _qtext(_vector_norm_squared(residual)),
            "local_residual_vector_sha256": _vector_sha256(residual),
        })
        return self.nodes[-1]

    def linear(
        self,
        name: str,
        actual: np.ndarray,
        terms: tuple[tuple[Node, str, Any], ...],
        operator: dict[str, Any],
    ) -> Node:
        return self._record(name=name, actual=actual, terms=terms, operator=operator)

    def y(self, parent: Node, name: str) -> Node:
        result = np.asarray(self.callback(parent.actual))
        if result.shape != parent.actual.shape or not np.isfinite(result).all():
            raise ValueError(f"Y callback returned malformed output at {name}")
        self.y_calls += 1
        return self.linear(name, result, ((parent, "Y", None),),
                           {"kind": "Y", "operator_sha256": self.exact_y_hash})

    def scale(self, parent: Node, *, name: str, float_factor: float, exact_factor: Fraction) -> Node:
        actual = float_factor * parent.actual
        return self.linear(name, actual, ((parent, "scale", exact_factor),),
                           {"kind": "scale", "factor_exact": _qtext(exact_factor),
                            "runtime_factor_hex": float(float_factor).hex()})

    def diagonal(self, parent: Node, *, name: str, float_diagonal: np.ndarray,
                 exact_diagonal: list[Fraction], diagonal_hash: str) -> Node:
        factors = np.asarray(float_diagonal)
        if parent.actual.ndim == 2:
            factors = factors[:, None]
        actual = factors * parent.actual
        return self.linear(name, actual, ((parent, "diag", exact_diagonal),),
                           {"kind": "diag", "diagonal_sha256": diagonal_hash})

    def add(self, left: Node, right: Node, *, name: str, sign: int = 1) -> Node:
        if sign not in (-1, 1):
            raise ValueError("linear DAG addition sign must be +/-1")
        actual = left.actual + right.actual if sign == 1 else left.actual - right.actual
        return self.linear(
            name, actual,
            ((left, "I", None), (right, "scale", Fraction(sign))),
            {"kind": "add" if sign == 1 else "subtract", "right_sign_exact": str(sign)},
        )

    def final_residual(self, output: Node, target: Sparse, input_node: Node) -> tuple[ExactVector, ExactVector]:
        target_value = _apply_sparse(target, input_node.exact_actual)
        residual = _vector_sub(output.exact_actual, target_value)
        contributions: ExactVector = [(Fraction(0), Fraction(0)) for _ in residual]
        for value in output.contributions.values():
            contributions = _vector_add(contributions, value)
        return residual, _vector_sub(residual, contributions)


def validate_trace(records: object, *, scope: str) -> dict[str, Any]:
    if scope != "pointwise_named_rhs":
        return {"status": "ABSTAIN_SCOPE", "valid": False}
    if not isinstance(records, list) or not records:
        return {"status": "ABSTAIN_EMPTY_TRACE", "valid": False}
    seen: set[str] = set()
    hashes = []
    output_hashes: dict[str, str] = {}
    for step, record in enumerate(records):
        if not isinstance(record, dict):
            return {"status": "ABSTAIN_TRACE_RECORD", "valid": False}
        node_id = record.get("node_id")
        if not isinstance(node_id, str) or node_id in seen:
            return {"status": "ABSTAIN_DUPLICATE_NODE", "valid": False}
        if record.get("step") != step:
            return {"status": "ABSTAIN_TRACE_ORDER", "valid": False}
        if not isinstance(record.get("output_sha256"), str) or len(record["output_sha256"]) != 64:
            return {"status": "ABSTAIN_OUTPUT_HASH", "valid": False}
        if not isinstance(record.get("operator"), dict):
            return {"status": "ABSTAIN_OPERATOR_DESCRIPTOR", "valid": False}
        if record.get("operator_sha256") != _canonical_sha256(record["operator"]):
            return {"status": "ABSTAIN_OPERATOR_HASH", "valid": False}
        if record["operator"].get("kind") == "named_input":
            if (record["operator"].get("layout") != "flattened site-major then color; one RHS"
                    or record["operator"].get("dtype") != "complex128"
                    or not isinstance(record["operator"].get("shape"), list)
                    or record.get("input_sha256") is None
                    or not isinstance(record.get("input_sha256"), str)
                    or len(record["input_sha256"]) != 64):
                return {"status": "ABSTAIN_INPUT_LAYOUT", "valid": False}
        parents = record.get("parents")
        if not isinstance(parents, list) or any(parent not in seen for parent in parents):
            return {"status": "ABSTAIN_PARENT_ORDER", "valid": False}
        parent_hashes = record.get("parent_output_sha256")
        if not isinstance(parent_hashes, list) or len(parent_hashes) != len(parents):
            return {"status": "ABSTAIN_PARENT_HASH_COUNT", "valid": False}
        if any(not isinstance(item, str) or len(item) != 64 for item in parent_hashes):
            return {"status": "ABSTAIN_PARENT_HASH", "valid": False}
        if any(parent_hash != output_hashes[parent]
               for parent, parent_hash in zip(parents, parent_hashes)):
            return {"status": "ABSTAIN_PARENT_HASH_MISMATCH", "valid": False}
        seen.add(node_id)
        output_hashes[node_id] = record["output_sha256"]
        hashes.append(_canonical_sha256(record))
    return {"status": "TRACE_SCHEMA_VALID", "valid": True,
            "node_count": len(records), "trace_sha256": _canonical_sha256(hashes)}


def _root_clenshaw(recorder: _Recorder, vector: Node, exact_coefficients: tuple[Fraction, ...]) -> Node:
    coeff_float = tuple(float(item) for item in exact_coefficients)
    degree = len(exact_coefficients) - 1

    def apply_z(argument: Node, prefix: str) -> Node:
        y1 = recorder.y(argument, f"{prefix}.Y1")
        y2 = recorder.y(y1, f"{prefix}.Y2")
        difference = recorder.add(y1, y2, name=f"{prefix}.Y1_minus_Y2", sign=-1)
        u = recorder.scale(difference, name=f"{prefix}.U_scale4", float_factor=4.0,
                           exact_factor=Fraction(4))
        twice = recorder.scale(u, name=f"{prefix}.Z_scale2", float_factor=2.0,
                               exact_factor=Fraction(2))
        return recorder.add(twice, argument, name=f"{prefix}.Z_minus_input", sign=-1)

    b_next = recorder.zero_like(vector.actual, "clenshaw.initial_zero")
    b_next2 = b_next
    for k in range(degree, 0, -1):
        if k == degree:
            current = recorder.scale(vector, name=f"clenshaw.b{k}.coefficient",
                                     float_factor=coeff_float[k], exact_factor=exact_coefficients[k])
        else:
            z = apply_z(b_next, f"clenshaw.k{k}.Z")
            twice = recorder.scale(z, name=f"clenshaw.b{k}.twice_Z",
                                   float_factor=2.0, exact_factor=Fraction(2))
            minus = recorder.add(twice, b_next2, name=f"clenshaw.b{k}.minus_previous2", sign=-1)
            coeff = recorder.scale(vector, name=f"clenshaw.b{k}.coefficient",
                                   float_factor=coeff_float[k], exact_factor=exact_coefficients[k])
            current = recorder.add(minus, coeff, name=f"clenshaw.b{k}.add_coefficient")
        b_next2, b_next = b_next, current
    z = apply_z(b_next, "clenshaw.final.Z")
    minus = recorder.add(z, b_next2, name="clenshaw.final.minus_previous2", sign=-1)
    coeff = recorder.scale(vector, name="clenshaw.final.coefficient",
                           float_factor=coeff_float[0], exact_factor=exact_coefficients[0])
    return recorder.add(minus, coeff, name="clenshaw.final.add_coefficient")


def _root_fixed_neumann(recorder: _Recorder, vector: Node, iterations: int = 4) -> Node:
    def apply_u(argument: Node, prefix: str) -> Node:
        y1 = recorder.y(argument, f"{prefix}.Y1")
        y2 = recorder.y(y1, f"{prefix}.Y2")
        difference = recorder.add(y1, y2, name=f"{prefix}.Y1_minus_Y2", sign=-1)
        return recorder.scale(difference, name=f"{prefix}.U_scale4", float_factor=4.0,
                              exact_factor=Fraction(4))

    partial = vector
    for j in range(1, iterations):
        u = apply_u(partial, f"neumann.stage{j}.U")
        difference = recorder.add(partial, u, name=f"neumann.stage{j}.partial_minus_U", sign=-1)
        half = recorder.scale(difference, name=f"neumann.stage{j}.half", float_factor=0.5,
                              exact_factor=Fraction(1, 2))
        partial = recorder.add(vector, half, name=f"neumann.stage{j}.add_input")
    return apply_u(partial, "neumann.final.U")


def _make_diagonal(controls: np.ndarray, index: int) -> tuple[np.ndarray, list[Fraction], str]:
    expanded = np.repeat(controls[index].reshape(-1), NCOLOR)
    exact = [Fraction(str(float(item))) for item in expanded]
    digest = _canonical_sha256([_qtext(item) for item in exact])
    return expanded, exact, digest


def _range_stress_controls(exact_y: Sparse, callback: Callable[[np.ndarray], np.ndarray]) -> dict[str, Any]:
    dimension = LENGTH**3 * NCOLOR
    eta = np.nextafter(0.0, 1.0)
    tiny = np.zeros((dimension, 1), dtype=np.complex128)
    tiny[0, 0] = eta
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        tiny_output = np.asarray(callback(tiny))
    tiny_exact = _apply_sparse(exact_y, _exact_vector(tiny))
    tiny_residual = _vector_sub(_exact_vector(tiny_output), tiny_exact)
    underflow_detected = (
        np.count_nonzero(tiny_output) == 0
        and _vector_norm_squared(tiny_exact) > 0
        and _vector_norm_squared(tiny_residual) > 0
    )

    large = np.full((dimension, 1), np.finfo(np.float64).max / 8,
                    dtype=np.complex128)
    large_hash = hashlib.sha256(large.tobytes() + b"named_rhs:large_finite").hexdigest()
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        large_output = np.asarray(callback(large))
    recorder = _Recorder(exact_y, _sparse_sha256(exact_y), callback)
    large_node = recorder.input(large, "large_finite_range_probe", large_hash)
    try:
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            recorder.y(large_node, "overflow_probe.Y")
        overflow_rejected = False
        overflow_status = "FINITE_OUTPUT_UNEXPECTED"
    except ValueError as exc:
        overflow_rejected = True
        overflow_status = str(exc)
    if not underflow_detected or not overflow_rejected:
        raise ArithmeticError("the requested tiny/large dynamic-range controls did not trigger")
    return {
        "planned_valid_failed_abstained": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
        "tiny_rhs": {
            "input": "smallest positive binary64 subnormal at one component",
            "input_hex": float(eta).hex(), "output_nonzero_component_count": int(np.count_nonzero(tiny_output)),
            "exact_target_residual_norm_squared_exact": _qtext(_vector_norm_squared(tiny_residual)),
            "underflow_detected": underflow_detected,
            "input_sha256": hashlib.sha256(tiny.tobytes()).hexdigest(),
            "output_sha256": _array_sha256(tiny_output),
        },
        "large_finite_rhs": {
            "input_component": "float64 max / 8",
            "nonfinite_output_component_count": int(np.count_nonzero(~np.isfinite(large_output))),
            "infinite_output_component_count": int(np.count_nonzero(np.isinf(large_output))),
            "nan_output_component_count": int(np.count_nonzero(np.isnan(large_output))),
            "overflow_rejected_by_Y_primitive": overflow_rejected,
            "status": overflow_status,
            "input_sha256": large_hash,
        },
    }


def _run_method(method: str, y: Sparse, controls: np.ndarray, value: np.ndarray,
                callback: Callable[[np.ndarray], np.ndarray]) -> dict[str, Any]:
    y_hash = _sparse_sha256(y)
    recorder = _Recorder(y, y_hash, callback)
    input_hash = hashlib.sha256(np.ascontiguousarray(value).tobytes() + b"named_rhs:normal_20261203").hexdigest()
    root_input = recorder.input(value, "normal_complex_named_rhs", input_hash)
    root_coefficients = _method_coefficients()[method]
    identity = _identity_sparse(len(y))
    one_minus_y = _sparse_add(identity, y, b=Fraction(-1))
    u = _sparse_scale(_sparse_matmul(y, one_minus_y), Fraction(4))
    root_target = _sparse_poly(u, root_coefficients)
    exact_branches = _exact_p_branches(y, controls, root_coefficients)
    branch_target = exact_branches["odd_shared_root_QKQ"]

    def root_action(argument: Node, label: str) -> Node:
        if method == "bernstein_clenshaw":
            return _root_clenshaw(recorder, argument, bernstein_sqrt_chebyshev_coefficients(4))
        if method == "fixed_neumann":
            # The implementation has an exact fixed recurrence, not coefficient multiplication.
            return _root_fixed_neumann(recorder, argument, iterations=4)
        raise ValueError(f"unsupported root method: {method}")

    root_right = root_action(root_input, "root1")
    y_r1 = recorder.y(root_right, "K.D1.right.Y")
    r1 = recorder.add(root_right, y_r1, name="K.D1.right.I_minus_Y", sign=-1)
    d1_float, d1_exact, d1_hash = _make_diagonal(controls, 1)
    d1 = recorder.diagonal(r1, name="K.D1.multiply", float_diagonal=d1_float,
                           exact_diagonal=d1_exact, diagonal_hash=d1_hash)
    y_d1 = recorder.y(d1, "K.D1.left.Y")
    term_d1 = recorder.add(d1, y_d1, name="K.D1.left.I_minus_Y", sign=-1)

    y_r3 = recorder.y(root_right, "K.D3.right.Y")
    d3_float, d3_exact, d3_hash = _make_diagonal(controls, 3)
    d3 = recorder.diagonal(y_r3, name="K.D3.multiply", float_diagonal=d3_float,
                           exact_diagonal=d3_exact, diagonal_hash=d3_hash)
    term_d3 = recorder.y(d3, "K.D3.left.Y")
    k_right = recorder.add(term_d1, term_d3, name="K.accumulate_D1_plus_D3")
    output = root_action(k_right, "root2")

    # Production P replay: compare the exact same odd branch as the caller uses.
    from .local_learned_smear_macro_error_ledger import _instrumented_p_branches
    production_y_calls = 0

    def production_callback(argument: np.ndarray) -> np.ndarray:
        nonlocal production_y_calls
        production_y_calls += 1
        return callback(argument)

    production_p, production_branches = _instrumented_p_branches(
        method, production_callback, value, controls,
    )
    if production_y_calls != 32:
        raise ArithmeticError(f"{method}: full P replay expected 32 Y callbacks, got {production_y_calls}")
    if not np.array_equal(output.actual, production_branches["odd_shared_root_QKQ"]):
        raise ArithmeticError(f"{method}: primitive DAG odd output differs from production P branch")

    exact_branch_residual, closure_remainder = recorder.final_residual(
        output, branch_target, root_input,
    )
    exact_root_residual, root_closure_remainder = recorder.final_residual(
        root_right, root_target, root_input,
    )
    branch_residual_reference = _vector_sub(
        _exact_vector(production_branches["odd_shared_root_QKQ"]),
        _apply_sparse(branch_target, _exact_vector(value)),
    )
    if exact_branch_residual != branch_residual_reference:
        raise ArithmeticError(f"{method}: final primitive residual differs from macro P branch residual")
    if any(real or imag for real, imag in closure_remainder):
        raise ArithmeticError(f"{method}: primitive residual DAG failed exact branch closure")
    if any(real or imag for real, imag in root_closure_remainder):
        raise ArithmeticError(f"{method}: root-only primitive DAG failed exact polynomial closure")

    final_contributions = output.contributions
    primitive_rows = []
    for node, record in zip(recorder.nodes, recorder.records):
        propagated = final_contributions.get(
            node.node_id, [(Fraction(0), Fraction(0)) for _ in node.exact_actual],
        )
        local_sq = _vector_norm_squared(node.residual)
        propagated_sq = _vector_norm_squared(propagated)
        primitive_rows.append({
            **record,
            "local_residual_l2_upper_exact": _qtext(_sqrt_upper(local_sq)),
            "propagated_to_odd_output_norm_squared_exact": _qtext(propagated_sq),
            "propagated_to_odd_output_l2_upper_exact": _qtext(_sqrt_upper(propagated_sq)),
            "propagated_vector_sha256": _vector_sha256(propagated),
        })
    trace_check = validate_trace(recorder.records, scope="pointwise_named_rhs")
    if not trace_check["valid"]:
        raise ArithmeticError(f"{method}: internally generated DAG trace failed validation")

    # Structural negative controls: one missing node, duplicated node, reordered trace,
    # altered operator receipt, and an attempted uniform-scope upgrade must all fail.
    missing = validate_trace(recorder.records[1:], scope="pointwise_named_rhs")
    duplicate = validate_trace(recorder.records + [recorder.records[-1]], scope="pointwise_named_rhs")
    reordered_records = list(recorder.records)
    reordered_records[1], reordered_records[2] = reordered_records[2], reordered_records[1]
    reordered = validate_trace(reordered_records, scope="pointwise_named_rhs")
    altered = [dict(item) for item in recorder.records]
    altered[1]["operator_sha256"] = "0" * 64
    bad_hash = validate_trace(altered, scope="pointwise_named_rhs")
    altered_layout = [dict(item) for item in recorder.records]
    altered_layout[0]["operator"] = dict(altered_layout[0]["operator"])
    altered_layout[0]["operator"]["layout"] = "transposed color/site order"
    altered_layout[0]["operator_sha256"] = _canonical_sha256(altered_layout[0]["operator"])
    bad_layout = validate_trace(altered_layout, scope="pointwise_named_rhs")
    uniform_attempt = validate_trace(recorder.records, scope="uniform_operator_norm")

    nonzero_id = next((node_id for node_id, vector in final_contributions.items()
                       if _vector_norm_squared(vector) > 0), None)
    if nonzero_id is None:
        raise ArithmeticError(f"{method}: fixture did not activate any local residual")
    omitted = [(Fraction(0), Fraction(0)) for _ in exact_branch_residual]
    for node_id, vector in final_contributions.items():
        if node_id != nonzero_id:
            omitted = _vector_add(omitted, vector)
    omitted_remainder = _vector_sub(exact_branch_residual, omitted)
    duplicated = _vector_add(
        exact_branch_residual, final_contributions[nonzero_id],
    )
    duplicate_remainder = _vector_sub(duplicated, exact_branch_residual)

    # A nonconstant D1 does not commute with Y; changing the recorded order is detectable.
    root_exact = _apply_sparse(root_target, _exact_vector(value))
    d1_float, d1_exact, _ = _make_diagonal(controls, 1)
    y_after_d1 = _apply_sparse(y, [(d*w[0], d*w[1]) for d, w in zip(d1_exact, root_exact)])
    d1_after_y = [(d*w[0], d*w[1]) for d, w in zip(d1_exact, _apply_sparse(y, root_exact))]
    reorder_residual = _vector_sub(y_after_d1, d1_after_y)

    # Complex-component permutation and outward-rounding direction controls.
    swapped = output.actual.real + 1j * output.actual.imag
    swapped = swapped.reshape(-1).copy()
    swapped[0] = output.actual.reshape(-1)[0].imag + 1j * output.actual.reshape(-1)[0].real
    complex_permutation_detected = _array_sha256(swapped) != _array_sha256(output.actual)
    nonzero_sq = next(_vector_norm_squared(node.residual) for node in recorder.nodes
                      if _vector_norm_squared(node.residual) > 0)
    exact_upper = _sqrt_upper(nonzero_sq)
    downward_neighbor = exact_upper - Fraction(1, 10**30)
    wrong_rounding_detected = downward_neighbor * downward_neighbor < nonzero_sq
    if not all((
        missing["status"] != "TRACE_SCHEMA_VALID",
        duplicate["status"] == "ABSTAIN_DUPLICATE_NODE",
        reordered["status"] == "ABSTAIN_TRACE_ORDER",
        bad_hash["status"] == "ABSTAIN_OPERATOR_HASH",
        bad_layout["status"] == "ABSTAIN_INPUT_LAYOUT",
        uniform_attempt["status"] == "ABSTAIN_SCOPE",
        _vector_norm_squared(omitted_remainder) > 0,
        _vector_norm_squared(duplicate_remainder) > 0,
        _vector_norm_squared(reorder_residual) > 0,
        complex_permutation_detected,
        wrong_rounding_detected,
    )):
        raise ArithmeticError(f"{method}: one of the primitive-DAG negative controls failed")

    return {
        "method": method,
        "scope": "pointwise_named_rhs",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "named_input_sha256": input_hash,
        "controls_d1_sha256": d1_hash,
        "controls_d3_sha256": d3_hash,
        "exact_y_sha256": y_hash,
        "exact_root_target_sha256": _sparse_sha256(root_target),
        "exact_odd_branch_target_sha256": _sparse_sha256(branch_target),
        "output_sha256": _array_sha256(output.actual),
        "production_odd_branch_byte_equal": True,
        "root_y_action_calls": sum(
            record["operator"].get("kind") == "Y"
            and record["name"].startswith(("clenshaw.", "neumann."))
            for record in recorder.records
        ),
        "full_odd_dag_y_action_calls": recorder.y_calls,
        "full_p_production_replay_y_action_calls": production_y_calls,
        "root_error_vector_norm_squared_exact": _qtext(_vector_norm_squared(exact_root_residual)),
        "branch_error_vector_norm_squared_exact": _qtext(_vector_norm_squared(exact_branch_residual)),
        "primitive_error_sum_remainder_norm_squared_exact": _qtext(
            _vector_norm_squared(closure_remainder),
        ),
        "primitive_error_sum_exact_zero": all(not real and not imag for real, imag in closure_remainder),
        "primitive_trace_validation": trace_check,
        "primitive_rows": primitive_rows,
        "negative_controls": {
            "missing_primitive_row_status": missing["status"],
            "duplicate_node_status": duplicate["status"],
            "reordered_node_status": reordered["status"],
            "operator_hash_mismatch_status": bad_hash["status"],
            "layout_mismatch_status": bad_layout["status"],
            "uniform_scope_attempt_status": uniform_attempt["status"],
            "missing_nonzero_residual_remainder_squared_exact": _qtext(
                _vector_norm_squared(omitted_remainder),
            ),
            "double_count_remainder_squared_exact": _qtext(
                _vector_norm_squared(duplicate_remainder),
            ),
            "D1_Y_reordering_residual_squared_exact": _qtext(
                _vector_norm_squared(reorder_residual),
            ),
            "complex_real_imag_permutation_detected": complex_permutation_detected,
            "downward_norm_rounding_detected": wrong_rounding_detected,
        },
        "limitations": [
            "Y callback residual is a single node; its internal stencil shifts, link multiply/add, and normalization are not split",
            "exact Fraction traces are pointwise observations for one normal complex RHS, not outward runtime bounds or induced operator norms",
            "the odd branch trace does not decompose the three even P branches, outer G operations, or final accumulation reduction",
            "no production SU(3), GPU/MPI, D06 bounded-risk, trainable-W or SLSQP gate was evaluated",
        ],
    }


def evaluate_primitive_dag() -> dict[str, Any]:
    shape, links, coefficients, controls = _identity_fixture()
    value, rhs_contract = _normal_rhs()
    exact_y = _exact_identity_y(LENGTH, NCOLOR)
    exact_y_hash = _sparse_sha256(exact_y)

    def callback(argument: np.ndarray) -> np.ndarray:
        return _matrix_free_y(argument, links, coefficients, shape)

    rows = [_run_method(method, exact_y, controls, value, callback) for method in METHODS]
    if rows[0]["named_input_sha256"] != rows[1]["named_input_sha256"]:
        raise ArithmeticError("fixed-Neumann and Bernstein DAGs did not share the named input")
    if rows[0]["controls_d1_sha256"] != rows[1]["controls_d1_sha256"]:
        raise ArithmeticError("fixed-Neumann and Bernstein DAGs did not share D1 controls")
    range_controls = _range_stress_controls(exact_y, callback)
    return {
        "schema": "d11-pointwise-odd-branch-primitive-dag-v1",
        "evidence_class": "CPU identity-link fixture; exact dyadic runtime vectors and exact Fraction linear maps",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "fixture": {
            "shape_zyx": list(shape), "ncolor": NCOLOR,
            "dtype": str(value.dtype), "links": "periodic identity SU(3)",
            "controls": "seeded nonconstant dyadic controls; same as macro ledger",
            "rhs_contract": rhs_contract,
            "named_input_sha256": rows[0]["named_input_sha256"],
            "exact_y_sha256": exact_y_hash,
        },
        "primitive_map_contract": {
            "arithmetic": "each binary64 node output/input converted exactly to dyadic Fraction",
            "local_residual": "actual node output minus exact linear map of the actual dyadic parent outputs",
            "propagation": "each local residual vector is propagated through downstream exact linear maps; shared parent contribution maps are merged by node id",
            "scope": "pointwise_named_rhs only; validator rejects uniform_operator_norm scope",
        },
        "planned_valid_failed_abstained": {
            "method_arms": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "primitive_nodes": {
                "planned": sum(len(row["primitive_rows"]) for row in rows),
                "valid": sum(len(row["primitive_rows"]) for row in rows),
                "failed": 0, "abstained": 0,
                "unit": "ordered primitive node; excludes input pseudo-node from runtime action count",
            },
            "production_receipts": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "rows": rows,
        "range_stress_controls": range_controls,
        "text_flow": (
            "shared normal named RHS and controls -> ordered Y/U/Z/root/D1/D3/K node DAG -> "
            "exact local dyadic residuals -> exact downstream vector propagation -> "
            "branch residual closes componentwise -> omission/double count/reorder/hash/layout controls reject -> "
            "tiny/large Y probes expose underflow and overflow limits"
        ),
        "source_sha256": {path: _sha256(ROOT / path) for path in SOURCE_PATHS},
    }


def _plot(path: Path, summary: dict[str, Any]) -> None:
    rows = summary["rows"]
    method_specs = (("fixed_neumann", "fixed Neumann", "#4778a8"),
                    ("bernstein_clenshaw", "Bernstein d=4", "#d18f32"))
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 8.8))
    for method, label, color in method_specs:
        row = next(item for item in rows if item["method"] == method)
        primitive = [item for item in row["primitive_rows"] if item["operator"].get("kind") != "named_input"]
        x = np.arange(len(primitive))
        local = [float(Fraction(item["local_residual_l2_upper_exact"])) for item in primitive]
        propagated = [float(Fraction(item["propagated_to_odd_output_l2_upper_exact"]))
                      for item in primitive]
        axis = axes[0, 0] if method == "fixed_neumann" else axes[0, 1]
        axis.plot(x, np.maximum(local, 1e-32), color="#8A9AA9", alpha=0.85,
                  linewidth=0.8, label="local node residual")
        axis.plot(x, np.maximum(propagated, 1e-32), color=color, alpha=0.95,
                  linewidth=1.1, label="propagated vector contribution")
        axis.set_yscale("log")
        axis.set_xlabel("operation index within this DAG")
        axis.set_ylabel("exact L2 norm upper bound")
        axis.set_title(f"{label}: local and propagated residuals", fontsize=10)
        axis.grid(alpha=0.24)
        axis.legend(fontsize=7)

    method_labels = [label for _, label, _ in method_specs]
    total_values = [float(_sqrt_upper(Fraction(row["branch_error_vector_norm_squared_exact"])))
                    for row in rows]
    root_values = [float(_sqrt_upper(Fraction(row["root_error_vector_norm_squared_exact"])))
                   for row in rows]
    x2 = np.arange(len(rows))
    width = 0.34
    axes[1, 0].bar(x2 - width/2, root_values, width, color="#7aa6c2", label="first root Q error")
    axes[1, 0].bar(x2 + width/2, total_values, width, color="#5d4a83", label="full odd QKQ error")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xticks(x2, method_labels)
    axes[1, 0].set_ylabel("exact pointwise residual L2 upper bound")
    axes[1, 0].set_title("Root and branch residual magnitudes", fontsize=10)
    axes[1, 0].grid(axis="y", alpha=0.24)
    axes[1, 0].legend(fontsize=7)

    categories = (("Y callback", lambda item: item["operator"].get("kind") == "Y"),
                 ("arithmetic", lambda item: item["operator"].get("kind") in {"scale", "add", "subtract"}),
                 ("D1/D3", lambda item: item["operator"].get("kind") == "diag"),
                 ("zero seed", lambda item: item["operator"].get("kind") == "exact_zero"))
    x3 = np.arange(len(categories))
    for index, (method, label, color) in enumerate(method_specs):
        row = next(item for item in rows if item["method"] == method)
        primitive = row["primitive_rows"]
        counts = [sum(predicate(item) for item in primitive) for _, predicate in categories]
        axes[1, 1].bar(x3 + (index - 0.5) * width, counts, width, color=color, label=label)
    axes[1, 1].set_xticks(x3, [name for name, _ in categories])
    axes[1, 1].set_ylabel("recorded operation nodes")
    axes[1, 1].set_title("DAG node counts (including root arithmetic)", fontsize=10)
    axes[1, 1].grid(axis="y", alpha=0.24)
    axes[1, 1].legend(fontsize=7)
    fig.suptitle("D11 odd shared-root primitive DAG | one normal complex RHS", fontsize=12)
    fig.text(0.5, 0.035,
             "Pointwise exact dyadic observation; not an outward or uniform operator-norm certificate",
             ha="center", fontsize=8.5)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite primitive-DAG report: {output_dir}")
    summary = evaluate_primitive_dag()
    output_dir.mkdir(parents=True)
    _plot(output_dir / "odd_branch_primitive_dag.png", summary)
    readme = """# D11 odd shared-root primitive DAG

Evidence class: one deterministic CPU identity-link fixture, using the same normal complex RHS and dyadic local controls as the macro/branch ledger. Each runtime binary64 output is treated as its exact dyadic value; ideal primitive maps use exact sparse Fraction `Y`, exact rational scalar coefficients, and exact dyadic `D1/D3` diagonals.

![Odd shared-root primitive DAG local and propagated residuals](odd_branch_primitive_dag.png)

The left panel separates each operation's local residual from that node's exact vector contribution propagated to the final `QKQ` output. The right panel shows the final exact vector-sum residual; for each arm the primitive contribution vectors close it component-by-component to the same odd-branch residual already recorded by the P-stage ledger. Nodes remain ordered and carry parent/output/operator hashes. A shared parent is referenced by node ID, so its contribution is propagated along each true consumer edge; copying the residual row or its norm does not count a new operation.

The traced odd path includes both root polynomial actions, every Y callback inside the root, `U/Z` construction and scalar/add/subtract stages, `D1` and `D3` multiplication, and K accumulation. It is byte-equal to the existing P-branch output. The methods use the same named RHS, controls, Y operator, and 20 odd-branch Y calls; the complete P replay remains 32 calls and the Gaussian sandwich 36. The fixed-Neumann and Bernstein arms have different exact polynomial targets, so their residual magnitudes are arithmetic diagnostics, not an approximation-quality or physical-risk ranking.

Text flow: `shared source/operator/layout/input hashes -> ordered odd-branch linear DAG -> exact local dyadic residual per node -> exact downstream propagation -> sum vectors -> compare with branch ledger -> bad order/missing/duplicate/hash/layout/scope controls fail closed -> min-subnormal and large-finite Y probes show underflow/overflow behavior`.

Limits: each whole canonical Y callback is one primitive node; its stencil shifts, link matrix multiply/add, and normalization are not yet split. The report is pointwise for one normal RHS, with exact-arithmetic residual accounting after observing the binary64 run; it does not provide an outward bound over all RHS or inputs. A separate one-call Y control confirms the smallest positive binary64 subnormal maps to an all-zero output with nonzero exact target; a `float64 max/8` finite input produces non-finite Y output and is rejected by the trace boundary. These are dynamic-range counterexamples, not production error bounds. The report does not split the three even P branches, outer G operations, final P accumulation reduction, or actual GPU/MPI/SU(3) kernel. Physical score remains null and production remains NOT_READY/UNCERTIFIED.

Reproduce with `PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_primitive_dag` and `PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_primitive_dag.py`. The runner refuses to overwrite its output directory.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8",
    )
    artifacts = ("README.md", "summary.json", "odd_branch_primitive_dag.png")
    (output_dir / "SHA256SUMS").write_text(
        "".join(f"{_sha256(output_dir / name)}  {name}\n" for name in artifacts),
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    report = build()
    print(json.dumps({
        "output_directory": str(DEFAULT_OUT),
        "rows": [{
            "method": row["method"], "nodes": row["primitive_trace_validation"]["node_count"],
            "y_calls": row["full_odd_dag_y_action_calls"],
            "qkq_residual_squared": row["branch_error_vector_norm_squared_exact"],
            "closed": row["primitive_error_sum_exact_zero"],
        } for row in report["rows"]],
        "production_status": report["production_status"],
    }, indent=2, sort_keys=True))
