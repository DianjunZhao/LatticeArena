"""Pointwise primitive-DAG ledger for the full D11 G^2 P G^2 CPU path.

This extends the odd-root trace to all P branches and both outer Gaussian
stages.  It is an identity-link, one-RHS exact-dyadic observation, not a
uniform floating-point error certificate.
"""
from __future__ import annotations

import hashlib
import json
import math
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
    _exact_p_branches,
    _exact_vector,
    _method_coefficients,
    _normal_rhs,
    _qtext,
    _sha256,
    _sparse_add,
    _sparse_matmul,
    _sparse_scale,
    _sparse_sha256,
    _sqrt_upper,
    _vector_add,
    _vector_norm_squared,
    _vector_sub,
)
from .local_learned_smear_primitive_dag import (
    Node,
    _Recorder,
    _array_sha256,
    _make_diagonal,
    _root_clenshaw,
    _root_fixed_neumann,
    _vector_sha256,
    validate_trace,
)
from .local_learned_smear_same_y_full_diagnostic import (
    LENGTH,
    NCOLOR,
    _exact_g2,
    _exact_identity_y,
    _matrix_free_y,
    _run_matrix_free,
)
from .local_learned_smear_subnormal_domain_diagnostic import _identity_fixture


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_full_primitive_dag_20261203_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_full_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_primitive_dag.py",
    "tasks/optimize_gaussian/local_learned_smear_macro_error_ledger.py",
    "tasks/optimize_gaussian/local_learned_smear_same_y_full_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_full_primitive_dag.py",
)
ARTIFACTS = ("README.md", "summary.json", "full_primitive_dag.png")
ExactVector = list[tuple[Fraction, Fraction]]
Sparse = list[dict[int, Fraction]]


def _identity_sparse(size: int) -> Sparse:
    return [{index: Fraction(1)} for index in range(size)]


class _FullRecorder(_Recorder):
    """Base recorder plus exact sparse-map nodes and operation name prefixes."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._name_prefix = ""

    def _apply_map(self, kind: str, parameter: Any, vector: ExactVector) -> ExactVector:
        if kind == "sparse":
            return _apply_sparse(parameter, vector)
        return super()._apply_map(kind, parameter, vector)

    def linear(self, name: str, actual: np.ndarray,
               terms: tuple[tuple[Node, str, Any], ...],
               operator: dict[str, Any]) -> Node:
        full_name = f"{self._name_prefix}.{name}" if self._name_prefix else name
        return super().linear(full_name, actual, terms, operator)

    def sparse_map(self, parent: Node, matrix: Sparse, actual: np.ndarray,
                   *, name: str, operator_name: str) -> Node:
        return self.linear(
            name, actual, ((parent, "sparse", matrix),),
            {"kind": operator_name, "operator_sha256": _sparse_sha256(matrix)},
        )


def _apply_one_minus_y(recorder: _FullRecorder, argument: Node, prefix: str) -> Node:
    y_value = recorder.y(argument, f"{prefix}.Y")
    return recorder.add(argument, y_value, name=f"{prefix}.I_minus_Y", sign=-1)


def _apply_r0(recorder: _FullRecorder, argument: Node, prefix: str) -> Node:
    once = _apply_one_minus_y(recorder, argument, f"{prefix}.first")
    return _apply_one_minus_y(recorder, once, f"{prefix}.second")


def _apply_r4(recorder: _FullRecorder, argument: Node, prefix: str) -> Node:
    first = recorder.y(argument, f"{prefix}.first_Y")
    return recorder.y(first, f"{prefix}.second_Y")


def _apply_g(recorder: _FullRecorder, argument: Node, prefix: str) -> Node:
    y_value = recorder.y(argument, f"{prefix}.Y")
    identity_term = recorder.scale(
        argument, name=f"{prefix}.identity_scale", float_factor=0.4,
        exact_factor=Fraction(2, 5),
    )
    y_term = recorder.scale(
        y_value, name=f"{prefix}.Y_scale", float_factor=1.2,
        exact_factor=Fraction(6, 5),
    )
    return recorder.add(identity_term, y_term, name=f"{prefix}.accumulate")


def _run_method(method: str, value: np.ndarray, controls: np.ndarray,
                links: np.ndarray, coefficients: np.ndarray, shape: tuple[int, int, int],
                exact_y: Sparse, exact_g2: Sparse, exact_p: Sparse,
                exact_branches: dict[str, Sparse]) -> dict[str, Any]:
    y_hash = _sparse_sha256(exact_y)
    y_calls = 0

    def callback(argument: np.ndarray) -> np.ndarray:
        nonlocal y_calls
        y_calls += 1
        return _matrix_free_y(argument, links, coefficients, shape)

    recorder = _FullRecorder(exact_y, y_hash, callback)
    input_hash = hashlib.sha256(
        np.ascontiguousarray(value).tobytes() + b"named_rhs:normal_20261203"
    ).hexdigest()
    source = recorder.input(value, "normal_complex_named_rhs", input_hash)

    left_g1 = _apply_g(recorder, source, "G.left1")
    left_g2 = _apply_g(recorder, left_g1, "G.left2")

    p_total = recorder.zero_like(left_g2.actual, "P.accumulate.zero")

    # Match the production P order: R0, R2, R4, then the odd shared-root branch.
    d0_float, d0_exact, d0_hash = _make_diagonal(controls, 0)
    r0_right = _apply_r0(recorder, left_g2, "P.R0.right")
    r0_weighted = recorder.diagonal(
        r0_right, name="P.R0.D0", float_diagonal=d0_float,
        exact_diagonal=d0_exact, diagonal_hash=d0_hash,
    )
    r0_branch = _apply_r0(recorder, r0_weighted, "P.R0.left")
    p_total = recorder.add(p_total, r0_branch, name="P.accumulate.after_R0")

    # sqrt(6) is irrational; treat the complete R2 D2 R2 branch as one exact
    # rational target node. Its local residual therefore includes both runtime
    # roundoff and the binary64 sqrt(6) coefficient conversion.
    d2_float, _, d2_hash = _make_diagonal(controls, 2)
    r2_operator = exact_branches["R2_D2_R2"]

    def apply_r2_actual(argument: np.ndarray) -> np.ndarray:
        once = argument - callback(argument)
        return math.sqrt(6.0) * callback(once)

    r2_right = apply_r2_actual(left_g2.actual)
    d2_column = d2_float[:, None] if left_g2.actual.ndim == 2 else d2_float
    r2_left_input = d2_column * r2_right
    r2_actual = apply_r2_actual(r2_left_input)
    r2_branch = recorder.sparse_map(
        left_g2, r2_operator, r2_actual, name="P.R2.D2.compound_sqrt6_branch",
        operator_name="exact_R2_D2_R2_rational_target",
    )
    p_total = recorder.add(p_total, r2_branch, name="P.accumulate.after_R2")

    d4_float, d4_exact, d4_hash = _make_diagonal(controls, 4)
    r4_right = _apply_r4(recorder, left_g2, "P.R4.right")
    r4_weighted = recorder.diagonal(
        r4_right, name="P.R4.D4", float_diagonal=d4_float,
        exact_diagonal=d4_exact, diagonal_hash=d4_hash,
    )
    r4_branch = _apply_r4(recorder, r4_weighted, "P.R4.left")
    p_total = recorder.add(p_total, r4_branch, name="P.accumulate.after_R4")

    exact_coefficients = _method_coefficients()[method]

    def root_action(argument: Node, prefix: str) -> Node:
        old_prefix = recorder._name_prefix
        recorder._name_prefix = prefix
        try:
            if method == "bernstein_clenshaw":
                return _root_clenshaw(
                    recorder, argument, bernstein_sqrt_chebyshev_coefficients(4),
                )
            if method == "fixed_neumann":
                return _root_fixed_neumann(recorder, argument, iterations=4)
            raise ValueError(f"unsupported root method: {method}")
        finally:
            recorder._name_prefix = old_prefix

    root_right = root_action(left_g2, "P.odd.root1")
    y_r1 = recorder.y(root_right, "P.odd.K.D1.right_Y")
    r1 = recorder.add(root_right, y_r1, name="P.odd.K.D1.right_I_minus_Y", sign=-1)
    d1_float, d1_exact, d1_hash = _make_diagonal(controls, 1)
    d1 = recorder.diagonal(
        r1, name="P.odd.K.D1.multiply", float_diagonal=d1_float,
        exact_diagonal=d1_exact, diagonal_hash=d1_hash,
    )
    y_d1 = recorder.y(d1, "P.odd.K.D1.left_Y")
    term_d1 = recorder.add(d1, y_d1, name="P.odd.K.D1.left_I_minus_Y", sign=-1)

    y_r3 = recorder.y(root_right, "P.odd.K.D3.right_Y")
    d3_float, d3_exact, d3_hash = _make_diagonal(controls, 3)
    d3 = recorder.diagonal(
        y_r3, name="P.odd.K.D3.multiply", float_diagonal=d3_float,
        exact_diagonal=d3_exact, diagonal_hash=d3_hash,
    )
    term_d3 = recorder.y(d3, "P.odd.K.D3.left_Y")
    k_right = recorder.add(term_d1, term_d3, name="P.odd.K.accumulate_D1_plus_D3")
    odd_branch = root_action(k_right, "P.odd.root2")
    p_total = recorder.add(p_total, odd_branch, name="P.accumulate.after_odd")

    right_g1 = _apply_g(recorder, p_total, "G.right1")
    output = _apply_g(recorder, right_g1, "G.right2")

    expected_g2pg2 = _sparse_matmul(
        exact_g2, _sparse_matmul(exact_p, exact_g2),
    )
    if expected_g2pg2 != _sparse_matmul(exact_g2, _sparse_matmul(
            _sparse_add(_sparse_add(_sparse_add(
                exact_branches["R0_D0_R0"], exact_branches["odd_shared_root_QKQ"]),
                exact_branches["R2_D2_R2"]), exact_branches["R4_D4_R4"]), exact_g2)):
        raise ArithmeticError("full target disagrees with the exact branch construction")

    exact_residual, closure = recorder.final_residual(output, expected_g2pg2, source)
    if any(real or imag for real, imag in closure):
        raise ArithmeticError(f"{method}: full primitive DAG does not close exactly")

    # Independent full-path and P-only byte comparisons bind the recorder to
    # the actual production-like callbacks and accumulation order.
    replay, replay_calls = _run_matrix_free(
        method, value, links, coefficients, shape, controls, full=True,
    )
    if replay_calls != 36 or y_calls != 36 or not np.array_equal(output.actual, replay):
        raise ArithmeticError(
            f"{method}: full replay mismatch or Y-call count {y_calls}/{replay_calls}"
        )
    from .local_learned_smear_macro_error_ledger import _instrumented_p_branches
    p_calls = 0

    def p_callback(argument: np.ndarray) -> np.ndarray:
        nonlocal p_calls
        p_calls += 1
        return _matrix_free_y(argument, links, coefficients, shape)

    p_replay, p_branches = _instrumented_p_branches(method, p_callback, left_g2.actual, controls)
    if p_calls != 32 or not np.array_equal(p_total.actual, p_replay):
        raise ArithmeticError(f"{method}: full P stage disagrees with instrumented P replay")
    if any(not np.array_equal(
            recorder._by_id[node_id].actual,
            p_branches[branch_name],
    ) for node_id, branch_name in (
            (r0_branch.node_id, "R0_D0_R0"),
            (r2_branch.node_id, "R2_D2_R2"),
            (r4_branch.node_id, "R4_D4_R4"),
            (odd_branch.node_id, "odd_shared_root_QKQ"),
    )):
        raise ArithmeticError(f"{method}: a traced P branch differs from production replay")

    contribution_groups: dict[str, ExactVector] = {}
    for node_id, vector in output.contributions.items():
        name = recorder._by_id[node_id].name
        if node_id == source.node_id:
            continue
        if name.startswith("G.left"):
            group = "outer_left_G2"
        elif name.startswith("G.right"):
            group = "outer_right_G2"
        elif name.startswith("P.R0"):
            group = "P_R0_D0_R0"
        elif name.startswith("P.R2"):
            group = "P_R2_D2_R2_compound"
        elif name.startswith("P.R4"):
            group = "P_R4_D4_R4"
        elif name.startswith("P.odd"):
            group = "P_odd_QKQ"
        elif name.startswith("P.accumulate"):
            group = "P_branch_accumulation"
        else:
            group = "other"
        contribution_groups[group] = (
            _vector_add(contribution_groups[group], vector)
            if group in contribution_groups else vector
        )
    grouped_total: ExactVector = [(Fraction(0), Fraction(0)) for _ in exact_residual]
    group_rows = []
    for group, vector in sorted(contribution_groups.items()):
        grouped_total = _vector_add(grouped_total, vector)
        squared = _vector_norm_squared(vector)
        group_rows.append({
            "group": group,
            "propagated_residual_norm_squared_exact": _qtext(squared),
            "propagated_residual_l2_upper_exact": _qtext(_sqrt_upper(squared)),
            "propagated_vector_sha256": _vector_sha256(vector),
        })
    if grouped_total != exact_residual:
        raise ArithmeticError(f"{method}: grouped residual vectors do not sum exactly")

    trace_check = validate_trace(recorder.records, scope="pointwise_named_rhs")
    if not trace_check["valid"]:
        raise ArithmeticError(f"{method}: full DAG trace rejected: {trace_check['status']}")
    missing = validate_trace(recorder.records[1:], scope="pointwise_named_rhs")
    duplicate = validate_trace(recorder.records + [recorder.records[-1],],
                               scope="pointwise_named_rhs")
    reordered_records = list(recorder.records)
    reordered_records[1], reordered_records[2] = reordered_records[2], reordered_records[1]
    reordered = validate_trace(reordered_records, scope="pointwise_named_rhs")
    return {
        "method": method,
        "scope": "pointwise_named_rhs",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "named_input_sha256": input_hash,
        "exact_y_sha256": y_hash,
        "exact_g2_sha256": _sparse_sha256(exact_g2),
        "exact_p_sha256": _sparse_sha256(exact_p),
        "full_target_sha256": _sparse_sha256(expected_g2pg2),
        "output_sha256": _array_sha256(output.actual),
        "production_full_path_byte_equal": True,
        "production_p_path_byte_equal": True,
        "full_y_callback_count": y_calls,
        "p_y_callback_count": p_calls,
        "traced_y_nodes": sum(row["operator"].get("kind") == "Y"
                               for row in recorder.records),
        "compound_r2_y_calls_not_internally_traced": 4,
        "primitive_node_count_including_input_and_zero_seed": len(recorder.records),
        "primitive_trace_validation": trace_check,
        "full_residual_norm_squared_exact": _qtext(_vector_norm_squared(exact_residual)),
        "full_residual_l2_upper_exact": _qtext(_sqrt_upper(_vector_norm_squared(exact_residual))),
        "residual_closure_remainder_norm_squared_exact": _qtext(_vector_norm_squared(closure)),
        "grouped_vector_closure_exact": True,
        "propagated_groups": group_rows,
        "branch_outputs": {
            "R0_D0_R0": _array_sha256(r0_branch.actual),
            "R2_D2_R2": _array_sha256(r2_branch.actual),
            "R4_D4_R4": _array_sha256(r4_branch.actual),
            "odd_shared_root_QKQ": _array_sha256(odd_branch.actual),
        },
        "negative_controls": {
            "missing_first_row_status": missing["status"],
            "duplicate_last_row_status": duplicate["status"],
            "reordered_rows_status": reordered["status"],
            "each_rejected": (not missing["valid"] and not duplicate["valid"]
                              and not reordered["valid"]),
        },
        "trace_records": recorder.records,
        "limitations": [
            "R2 D2 R2 is one compound node because its two sqrt(6) factors are irrational; its four Y calls are counted but not internally decomposed",
            "each canonical Y callback remains one node; shift, link matmul, stencil accumulation, and /12 normalization are not split",
            "one normal complex RHS on a CPU identity-link fixture; exact dyadic accounting after observing execution, not outward rounding or an induced operator norm",
            "no production SU(3), GPU/MPI, trained W, SLSQP, bounded block-risk, or physical score was evaluated",
        ],
    }


def evaluate_full_primitive_dag() -> dict[str, Any]:
    shape, links, coefficients, controls = _identity_fixture()
    value, rhs_contract = _normal_rhs()
    exact_y = _exact_identity_y(LENGTH, NCOLOR)
    exact_g2 = _exact_g2(exact_y)
    polynomial_coefficients = _method_coefficients()
    branch_matrices_by_method = {
        method: _exact_p_branches(exact_y, controls, polynomial_coefficients[method])
        for method in METHODS
    }
    p_matrices_by_method = {}
    for method, branches in branch_matrices_by_method.items():
        total: Sparse = [{} for _ in exact_y]
        for branch in branches.values():
            total = _sparse_add(total, branch)
        p_matrices_by_method[method] = total
    rows = []
    for method in METHODS:
        branches = branch_matrices_by_method[method]
        rows.append(_run_method(
            method, value, controls, links, coefficients, shape, exact_y, exact_g2,
            p_matrices_by_method[method], branches,
        ))
    if rows[0]["named_input_sha256"] != rows[1]["named_input_sha256"]:
        raise ArithmeticError("method arms did not use the same named RHS")
    return {
        "schema": "d11-full-g2-p-g2-pointwise-primitive-dag-v1",
        "evidence_class": "single CPU identity-link complex RHS with exact dyadic residual accounting",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "fixture": {
            "shape_zyx": list(shape), "ncolor": NCOLOR,
            "dtype": str(value.dtype), "links": "periodic identity SU(3)",
            "controls": "same seeded nonconstant dyadic controls as prior D11 ledgers",
            "rhs_contract": rhs_contract,
            "named_input_sha256": rows[0]["named_input_sha256"],
            "Y_sha256": _sparse_sha256(exact_y),
        },
        "accounting": {
            "expected_full_y_callbacks_per_rhs": 36,
            "observed_full_y_callbacks_by_method": [row["full_y_callback_count"] for row in rows],
            "P_y_callbacks_per_rhs": 32,
            "outer_G2_y_callbacks_per_rhs": 4,
            "compound_R2_calls_hidden_inside_single_DAG_node": 4,
            "common_exact_full_target_within_each_method": True,
            "method_polynomial_targets_differ": True,
        },
        "planned_valid_failed_abstained": {
            "method_arms": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "production_receipts": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "rows": rows,
        "text_flow": (
            "same named RHS and controls -> left G stages -> ordered R0/R2/R4/odd P branches -> "
            "explicit P accumulation -> right G stages -> exact G2 P G2 target -> "
            "local dyadic residual vectors propagated through exact sparse maps -> "
            "category vectors sum componentwise to end-to-end residual -> byte replay, trace and negative controls"
        ),
        "source_sha256": {path: _sha256(ROOT / path) for path in SOURCE_PATHS},
    }


def _plot(path: Path, summary: dict[str, Any]) -> None:
    categories = [row["group"] for row in summary["rows"][0]["propagated_groups"]]
    by_method = {
        row["method"]: {item["group"]: float(Fraction(item["propagated_residual_l2_upper_exact"]))
                        for item in row["propagated_groups"]}
        for row in summary["rows"]
    }
    x = np.arange(len(categories))
    width = 0.36
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.0))
    colors = {"fixed_neumann": "#4778a8", "bernstein_clenshaw": "#c56c45"}
    for offset, method in enumerate(METHODS):
        values = [max(by_method[method].get(category, 0.0), 1e-30) for category in categories]
        axes[0].bar(x + (offset - 0.5) * width, values, width,
                    label=method.replace("_", " "), color=colors[method])
    axes[0].set_yscale("log")
    axes[0].set_xticks(x, [category.replace("_", "\n") for category in categories], fontsize=7)
    axes[0].set_ylabel("outward decimal upper of propagated vector norm")
    axes[0].set_title("Contribution vectors after the full G²PG² chain")
    axes[0].legend(frameon=False, fontsize=8)
    axes[0].grid(axis="y", alpha=0.25)

    total = [float(Fraction(row["full_residual_l2_upper_exact"])) for row in summary["rows"]]
    bars = axes[1].bar(np.arange(2), total, color=[colors[item] for item in METHODS])
    for bar, value in zip(bars, total):
        axes[1].text(bar.get_x() + bar.get_width()/2, value * 0.88,
                     f"{value:.2e}", ha="center", va="center", fontsize=8,
                     color="white", fontweight="bold")
    axes[1].set_xticks(
        np.arange(2), [item.replace("_", "\n") + "\n36 Y calls" for item in METHODS],
    )
    axes[1].set_ylabel("full exact-target residual L2 upper")
    axes[1].set_title("End-to-end pointwise residual")
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle("D11 full-path primitive DAG (CPU identity-link, one RHS)")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _write_readme(path: Path, summary: dict[str, Any]) -> None:
    rows = [
        "# D11 full G²PG² pointwise primitive-DAG ledger",
        "",
        "**Evidence class:** one `complex128` RHS on the periodic 4³ identity-link CPU fixture. Runtime values are interpreted as exact dyadic inputs after execution; each node residual is propagated through exact rational maps.",
        "",
        "![Full-path DAG residual contributions](full_primitive_dag.png)",
        "",
        "The trace now covers both outer `G²` stages, all four `P` branches, and the sequential `P` branch accumulation. Both root methods make 36 Y callback calls and byte-match the existing full matrix-free path. For each method, exact propagated residual vectors grouped by stage sum componentwise to the exact end-to-end residual against that method's rational `G²PG²` target.",
        "",
        "| Root method | Primitive records | Y callbacks | Traced Y nodes | End-to-end residual L2 upper | Exact closure remainder² |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in summary["rows"]:
        rows.append(
            f"| `{row['method']}` | {row['primitive_node_count_including_input_and_zero_seed']} | "
            f"{row['full_y_callback_count']} | {row['traced_y_nodes']} | "
            f"`{float(Fraction(row['full_residual_l2_upper_exact'])):.6e}` | "
            f"`{row['residual_closure_remainder_norm_squared_exact']}` |"
        )
    rows += [
        "",
        "Text flow: `same input/control/operator hashes -> left G stages -> R0/R2/R4/odd P branches -> explicit branch-sum nodes -> right G stages -> exact sparse G²PG² target -> exact vector residual propagation -> category closure + production byte replay`.",
        "",
        "`R2 D2 R2` is recorded as one compound node because the production factor uses two irrational `sqrt(6)` scalars. Its four Y calls are counted and its total residual is measured against the exact rational `6 Y(I−Y) D2 Y(I−Y)Y` branch; individual internal roundoff sources are not separated. Each canonical Y callback is also still one node: periodic shifts, link matrix multiplication, stencil accumulation and normalization remain aggregated.",
        "",
        "The exact Fraction ledger is a pointwise observation after one CPU run, not an outward bound over all RHS or a GPU/MPI error receipt. The fixed-Neumann and Bernstein polynomial targets differ, so residual magnitudes do not rank their approximation bias. No trainable-W, SLSQP, D06 bounded block-risk, production SU(3), or physical score was evaluated. Production remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.",
        "",
        "Reproduce with `PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_full_primitive_dag` and `PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_full_primitive_dag.py`. The output directory is no-clobber.",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def build(output_dir: Path = DEFAULT_OUT) -> dict[str, Any]:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    summary = evaluate_full_primitive_dag()
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "full_primitive_dag.png", summary)
    _write_readme(output_dir / "README.md", summary)
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    manifest = {name: _sha256(output_dir / name) for name in ARTIFACTS}
    (output_dir / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in manifest.items()),
        encoding="utf-8",
    )
    summary["artifact_sha256"] = manifest
    # Keep the summary hash fixed in the report: the manifest authenticates the
    # pre-manifest summary, while source hashes bind the code that regenerates it.
    return summary


def main() -> int:
    summary = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "methods": [{
            "method": row["method"],
            "full_y_calls": row["full_y_callback_count"],
            "residual_l2_upper": row["full_residual_l2_upper_exact"],
            "closure_remainder_squared": row["residual_closure_remainder_norm_squared_exact"],
        } for row in summary["rows"]],
        "production_status": summary["production_status"],
        "physical_score": summary["physical_score"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
