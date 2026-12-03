from __future__ import annotations

import hashlib
import json
from fractions import Fraction

import numpy as np

from tasks.optimize_gaussian.features import shift
from tasks.optimize_gaussian.local_learned_smear_full_primitive_dag import _exact_vector
from tasks.optimize_gaussian.local_learned_smear_macro_error_ledger import _apply_sparse
from tasks.optimize_gaussian.local_learned_smear_y_stencil_primitive_dag import (
    _shift_matrix,
    evaluate_y_stencil_primitive_dag,
    _rational_su3_fixture,
    run,
)


def test_periodic_shift_permutations_match_features_shift_convention() -> None:
    rng = np.random.default_rng(20261203)
    field = rng.normal(size=(4, 4, 4, 3, 1)) + 1j * rng.normal(size=(4, 4, 4, 3, 1))
    for direction in range(3):
        for displacement in (-1, 1):
            exact = _apply_sparse(
                _shift_matrix(4, 3, direction, displacement), _exact_vector(field.reshape(-1, 1)),
            )
            expected = np.asarray([complex(float(re), float(im)) for re, im in exact])
            actual = shift(field, displacement, direction).reshape(-1)
            np.testing.assert_array_equal(actual, expected)


def test_nontrivial_complex_link_fixture_is_spatially_varying_su3() -> None:
    _shape, links, coefficients, _exact_links, _exact_coefficients = _rational_su3_fixture()
    identity = np.eye(3, dtype=np.complex128)
    for direction in range(3):
        assert len({links[direction, z, y, x].tobytes()
                    for z in range(4) for y in range(4) for x in range(4)}) > 1
        for z in range(4):
            for y in range(4):
                for x in range(4):
                    link = links[direction, z, y, x]
                    np.testing.assert_allclose(link.conj().T @ link, identity, atol=2e-16, rtol=0)
                    assert abs(np.linalg.det(link) - 1.0) < 5e-16
    assert set(np.unique(coefficients)) == {0.25, 0.5, 0.75}
    assert np.count_nonzero(links[0, 0, 0, 0]) == 9


def test_y_callback_trace_byte_matches_and_exact_residual_groups_close() -> None:
    summary = evaluate_y_stencil_primitive_dag()
    assert summary["accounting"]["byte_match_kernel"] is True
    assert summary["accounting"]["byte_match_matrix_free_y"] is True
    assert summary["accounting"]["expected_internal_nodes"] == 28
    assert summary["accounting"]["observed_internal_nodes_including_input"] == 28
    assert summary["accounting"]["exact_target_residual_closure_remainder_squared"] == "0/1"
    assert summary["accounting"]["primitive_group_vector_sum_matches_full_residual"] is True
    groups = {row["group"]: row for row in summary["primitive_groups"]}
    assert "multiply by 5I" in groups
    assert groups["field shift"]["propagated_residual_norm_upper"] == "0/1"
    assert Fraction(groups["spatially varying SU(3) link matmul"]["propagated_residual_norm_upper"]) > 0
    assert Fraction(groups["coefficient multiply"]["propagated_residual_norm_upper"]) > 0
    assert summary["negative_controls"]["all_rejected"] is True
    assert summary["negative_controls"]["missing_backward_conjugation"] == "DETECTED"
    secondary = evaluate_y_stencil_primitive_dag(rhs_seed=20261204)
    assert secondary["accounting"]["byte_match_kernel"] is True
    assert secondary["accounting"]["byte_match_matrix_free_y"] is True
    assert secondary["accounting"]["exact_target_residual_closure_remainder_squared"] == "0/1"
    assert secondary["negative_controls"]["missing_backward_conjugation"] == "DETECTED"
    assert summary["physical_score"] is None


def test_y_callback_report_hashes_figure_and_keeps_gate_null(tmp_path) -> None:
    output = tmp_path / "y-dag"
    result = run(output)
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["physical_score"] is None
    assert summary["rhs_crosscheck"]["seed"] == 20261204
    assert summary["rhs_crosscheck"]["byte_match_kernel"] is True
    assert summary["rhs_crosscheck"]["exact_target_residual_closure_remainder_squared"] == "0/1"
    assert (output / "y_stencil_primitives.png").stat().st_size > 1000
    for name, digest in result["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    for name, digest in summary["source_sha256"].items():
        path = run.__globals__["ROOT"] / name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
