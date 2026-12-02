"""Exact controls for F-lane complex-Hermitian realification."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    finite_complex_matrix_dual_dictionary,
    finite_matrix_dual_dictionary,
    propose_complex_matrix_rational_dual_exclusion,
    verify_complex_matrix_rational_dual,
)
from tasks.wilson_loop.f_lane_complex_matrix_rational_dual_diagnostic import run


def _c(re=0, im=0):
    return (Fraction(re), Fraction(im))


def _cadd(left, right):
    return left[0] + right[0], left[1] + right[1]


def _cmul(left, right):
    return left[0] * right[0] - left[1] * right[1], left[0] * right[1] + left[1] * right[0]


def _cconj(value):
    return value[0], -value[1]


def _cmatmul(left, right):
    result = [[_c() for _ in right[0]] for _ in left]
    for i in range(len(left)):
        for j in range(len(right[0])):
            for k in range(len(right)):
                result[i][j] = _cadd(result[i][j], _cmul(left[i][k], right[k][j]))
    return result


def _dagger(matrix):
    return [[_cconj(matrix[j][i]) for j in range(len(matrix))]
            for i in range(len(matrix[0]))]


def _encode(matrix):
    return [[{"re": f"{item[0].numerator}/{item[0].denominator}",
              "im": f"{item[1].numerator}/{item[1].denominator}"}
             for item in row] for row in matrix]


def _real_matrix(matrix):
    return [[_c(value, 0) for value in row] for row in matrix]


def _complex_congruence(matrix, unitary):
    return _cmatmul(_cmatmul(_dagger(unitary), matrix), unitary)


def _block_unitary(unitary):
    size = len(unitary)
    result = [[_c() for _ in range(2 * size)] for _ in range(2 * size)]
    for block in range(2):
        for i in range(size):
            for j in range(size):
                result[block * size + i][block * size + j] = unitary[i][j]
    return result


def _moments(off_diagonal="0"):
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    half = [["1/2" if i == j else "0" for j in range(3)] for i in range(3)]
    quarter = [["1/4" if i == j else "0" for j in range(3)] for i in range(3)]
    eighth = [["1/8" if i == j else "0" for j in range(3)] for i in range(3)]
    second = [row[:] for row in quarter]
    second[0][1] = second[1][0] = off_diagonal
    return [identity, half, second, eighth]


def _fixture_with_unitary(unitary, off_diagonal="1/10"):
    moments = [_encode(_complex_congruence(_real_matrix(matrix), unitary))
               for matrix in _moments(off_diagonal)]
    base = finite_matrix_dual_dictionary("compact")[0]
    block_u = _block_unitary(unitary)
    z_b = _encode(_complex_congruence(_real_matrix(base["z_b"]), block_u))
    z_c = _encode(_complex_congruence(_real_matrix(base["z_c"]), block_u))
    return moments, z_b, z_c


def _identity3():
    return [[_c(1 if i == j else 0) for j in range(3)] for i in range(3)]


def _phase_i_kernel2():
    return [[_c(1), _c(), _c()], [_c(), _c(0, 1), _c()], [_c(), _c(), _c(1)]]


def _rational_su2_unitary():
    return [
        [_c("3/5"), _c(0, "4/5"), _c()],
        [_c(0, "4/5"), _c("3/5"), _c()],
        [_c(), _c(), _c(1)],
    ]


def _complex_box_with_imaginary_interval():
    matrices = []
    for real in (
        [["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]],
        [["1/2", "0", "0"], ["0", "1/2", "0"], ["0", "0", "1/2"]],
        [["1/4", "0", "0"], ["0", "1/4", "0"], ["0", "0", "1/4"]],
        [["1/8", "0", "0"], ["0", "1/8", "0"], ["0", "0", "1/8"]],
    ):
        matrices.append([[{"re": value, "im": "0"} for value in row] for row in real])
    matrices[2][0][1] = {"re": "0", "im": ["1/20", "1/10"]}
    matrices[2][1][0] = {"re": "0", "im": ["-1/10", "-1/20"]}
    return matrices


def _verify(moments, z_b, z_c, *, x=("49/100", "51/100"), lambdas=("0", "0", "0")):
    return verify_complex_matrix_rational_dual(
        moments, x_interval=list(x), q_upper_by_kernel=["0", "0", "0"],
        z_b=z_b, z_c=z_c, lambdas=list(lambdas),
    )


def test_pure_imaginary_cross_channel_exclusion_and_trace_factor_two():
    moments, z_b, z_c = _fixture_with_unitary(_phase_i_kernel2())
    result = _verify(moments, z_b, z_c)
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["max_phi_upper_exact"] == "-3/16"
    assert result["max_phi_upper_exact_realified"] == "-3/8"
    assert result["pairing_normalization"]["realification_identity"] == (
        "Tr(R(Z) R(M)) = 2 Re Tr(Z^dagger M)"
    )
    assert result["physical_score"] is None and result["certified"] is False


def test_re_im_outer_box_and_conjugate_interval_are_checked_exactly():
    candidate = finite_complex_matrix_dual_dictionary()[1]
    result = _verify(_complex_box_with_imaginary_interval(), candidate["z_b"], candidate["z_c"])
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["max_phi_upper_exact"] == "-7/80"
    assert result["max_phi_upper_exact_realified"] == "-7/40"

    malformed = _complex_box_with_imaginary_interval()
    malformed[2][1][0] = {"re": "0", "im": ["-1/20", "-1/100"]}
    rejected = _verify(malformed, candidate["z_b"], candidate["z_c"])
    assert rejected["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    assert "conjugate" in rejected["reasons"][0]


def test_q_diagonal_is_duplicated_once_per_realified_sector():
    moments = [_encode(_real_matrix(matrix)) for matrix in _moments()]
    candidate = finite_complex_matrix_dual_dictionary()[-1]
    result = verify_complex_matrix_rational_dual(
        moments, x_interval=["7/10", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=candidate["z_b"], z_c=candidate["z_c"], lambdas=candidate["lambdas"],
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["max_phi_upper_exact"] == "-3/25"
    assert result["q_matrix_bernstein_check"]["psd_proved_on_interval"] is True
    assert "duplicated" in result["pairing_normalization"]["q_and_lambda_embedding"]

    perturbed_q = verify_complex_matrix_rational_dual(
        moments, x_interval=["7/10", "4/5"], q_upper_by_kernel=["1", "0", "0"],
        z_b=candidate["z_b"], z_c=candidate["z_c"], lambdas=candidate["lambdas"],
    )
    assert perturbed_q["status"] == "UNRESOLVED_Q_PSD_NOT_PROVED"
    assert perturbed_q["certified_exclusion"] is False


def test_zero_margin_and_positive_node_are_retained():
    moments, z_b, z_c = _fixture_with_unitary(_phase_i_kernel2(), "1/160")
    boundary = _verify(moments, z_b, z_c)
    assert boundary["status"] == "UNRESOLVED_REGION_RETAINED"
    assert boundary["max_phi_upper_exact"] == "0/1"

    positive_moments, positive_zb, positive_zc = _fixture_with_unitary(_identity3(), "0")
    positive = _verify(positive_moments, positive_zb, positive_zc, x=("9/20", "11/20"))
    assert positive["status"] == "UNRESOLVED_REGION_RETAINED"
    assert Fraction(positive["max_phi_upper_exact"]) >= 0


def test_global_rational_unitary_congruence_preserves_certificate_margin():
    identity_fixture = _fixture_with_unitary(_identity3())
    rotated_fixture = _fixture_with_unitary(_rational_su2_unitary())
    identity_result = _verify(*identity_fixture)
    rotated_result = _verify(*rotated_fixture)
    assert identity_result["status"] == rotated_result["status"] == "CERTIFIED_EXCLUSION"
    assert identity_result["max_phi_upper_exact"] == rotated_result["max_phi_upper_exact"]


def test_bad_diagonal_and_nonhermitian_dual_abstain():
    moments, z_b, z_c = _fixture_with_unitary(_phase_i_kernel2())
    bad_diagonal = _complex_box_with_imaginary_interval()
    bad_diagonal[0][0][0] = {"re": "1", "im": "1/100"}
    result = _verify(bad_diagonal, z_b, z_c)
    assert result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    assert "imaginary interval" in result["reasons"][0]

    malformed_dual = [[item.copy() for item in row] for row in z_c]
    malformed_dual[4][0] = {"re": "0", "im": "1"}
    result = _verify(moments, z_b, malformed_dual)
    assert result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    assert "imaginary parts antisymmetric" in result["reasons"][0]

    non_psd = [[{"re": "0", "im": "0"} for _ in range(6)] for _ in range(6)]
    non_psd[0][0] = {"re": "-1", "im": "0"}
    zero_dual = [[{"re": "0", "im": "0"} for _ in range(6)] for _ in range(6)]
    result = _verify(moments, non_psd, zero_dual)
    assert result["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    assert "positive semidefinite" in result["reasons"][0]


def test_x_extrapolation_and_candidate_budget_fail_closed():
    moments, z_b, z_c = _fixture_with_unitary(_phase_i_kernel2())
    extrapolated = _verify(moments, z_b, z_c, x=("49/100", "101/100"))
    assert extrapolated["status"] == "ABSTAIN_COMPLEX_HERMITIAN_INPUT"
    assert extrapolated["certified_exclusion"] is False

    capped = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        max_candidates=1,
    )
    assert capped["status"] == "UNRESOLVED_REGION_RETAINED"
    assert capped["candidate_denominator"] == {
        "planned": 3, "valid": 1, "failed": 0, "abstained": 2,
        "evaluated": 1, "early_certificate_stop": 0, "budget_stop": 2,
    }


def test_complex_proposer_finds_phase_rotated_certificate_and_counts_early_stop():
    moments, _, _ = _fixture_with_unitary(_phase_i_kernel2())
    result = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["certificate"]["candidate_id"] == "cross_channel_rank1_kernel2_i"
    denominator = result["candidate_denominator"]
    assert denominator["planned"] == 3
    assert denominator["early_certificate_stop"] == denominator["planned"] - denominator["evaluated"]


def test_diagnostic_plot_and_hash_manifests_are_reproducible(tmp_path):
    output = tmp_path / "complex-dual"
    summary = run(output)
    assert summary["scenario_denominator"] == {"planned": 7, "valid": 7, "failed": 0, "abstained": 0}
    assert summary["physical_evidence_denominator"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "complex_dual_outcomes.png").is_file()
    artifact_hashes = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifact_hashes["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for name, expected in source_hashes.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
