"""Synthetic exact diagnostics for F-lane complex-Hermitian realification."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    finite_complex_matrix_dual_dictionary,
    finite_matrix_dual_dictionary,
    propose_complex_matrix_rational_dual_exclusion,
    verify_complex_matrix_rational_dual,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/f_lane_complex_matrix_rational_dual_20261203_v1"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_matrix_rational_dual.py",
    "tasks/wilson_loop/f_lane_complex_matrix_rational_dual_diagnostic.py",
    "tests/test_wilson_f_lane_complex_matrix_rational_dual.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _c(re=0, im=0):
    return Fraction(re), Fraction(im)


def _cadd(left, right):
    return left[0] + right[0], left[1] + right[1]


def _cmul(left, right):
    return left[0] * right[0] - left[1] * right[1], left[0] * right[1] + left[1] * right[0]


def _cconj(value):
    return value[0], -value[1]


def _matmul(left, right):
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


def _congruence(matrix, unitary):
    return _matmul(_matmul(_dagger(unitary), matrix), unitary)


def _block_unitary(unitary):
    n = len(unitary)
    result = [[_c() for _ in range(2 * n)] for _ in range(2 * n)]
    for block in range(2):
        for i in range(n):
            for j in range(n):
                result[block * n + i][block * n + j] = unitary[i][j]
    return result


def _moments(off_diagonal="0"):
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    half = [["1/2" if i == j else "0" for j in range(3)] for i in range(3)]
    quarter = [["1/4" if i == j else "0" for j in range(3)] for i in range(3)]
    eighth = [["1/8" if i == j else "0" for j in range(3)] for i in range(3)]
    second = [row[:] for row in quarter]
    second[0][1] = second[1][0] = off_diagonal
    return [identity, half, second, eighth]


def _fixture(unitary, off_diagonal="1/10"):
    moments = [_encode(_congruence(_real_matrix(matrix), unitary))
               for matrix in _moments(off_diagonal)]
    candidate = finite_matrix_dual_dictionary("compact")[0]
    block_u = _block_unitary(unitary)
    z_b = _encode(_congruence(_real_matrix(candidate["z_b"]), block_u))
    z_c = _encode(_congruence(_real_matrix(candidate["z_c"]), block_u))
    return moments, z_b, z_c


def _unitary_phase2():
    return [[_c(1), _c(), _c()], [_c(), _c(0, 1), _c()], [_c(), _c(), _c(1)]]


def _identity3():
    return [[_c(1 if i == j else 0) for j in range(3)] for i in range(3)]


def _realify_box(real_moments):
    return [_encode(_real_matrix(matrix)) for matrix in real_moments]


def _imaginary_interval_box():
    box = []
    for diagonal in ("1", "1/2", "1/4", "1/8"):
        matrix = [[{"re": diagonal if i == j else "0", "im": "0"}
                   for j in range(3)] for i in range(3)]
        box.append(matrix)
    box[2][0][0]["re"] = "1/4"
    box[2][1][1]["re"] = "1/4"
    box[2][2][2]["re"] = "1/4"
    box[2][0][1] = {"re": "0", "im": ["1/20", "1/10"]}
    box[2][1][0] = {"re": "0", "im": ["-1/10", "-1/20"]}
    return box


def _verify(moments, z_b, z_c, *, x=("49/100", "51/100"), lambdas=("0", "0", "0")):
    return verify_complex_matrix_rational_dual(
        moments, x_interval=list(x), q_upper_by_kernel=["0", "0", "0"],
        z_b=z_b, z_c=z_c, lambdas=list(lambdas),
    )


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    real_id = _identity3()
    pure_imag = _unitary_phase2()
    pure_box, _, _ = _fixture(pure_imag)
    phase_witness = finite_complex_matrix_dual_dictionary()[1]
    real_witness = finite_complex_matrix_dual_dictionary()[0]
    q_witness = finite_complex_matrix_dual_dictionary()[-1]

    imaginary_interval = _imaginary_interval_box()
    real_controls = _realify_box(_moments())
    cases = {
        "pure_imaginary_cross": _verify(pure_box, phase_witness["z_b"], phase_witness["z_c"]),
        "re_im_outer_box": _verify(imaginary_interval, phase_witness["z_b"], phase_witness["z_c"]),
        "q_diagonal_duplicate": verify_complex_matrix_rational_dual(
            real_controls, x_interval=["7/10", "4/5"],
            q_upper_by_kernel=["0", "0", "0"], z_b=q_witness["z_b"],
            z_c=q_witness["z_c"], lambdas=q_witness["lambdas"],
        ),
        "zero_margin": _verify(*_fixture(pure_imag, "1/160")),
        "positive_node": _verify(*_fixture(real_id, "0"), x=("9/20", "11/20")),
        "candidate_cap": propose_complex_matrix_rational_dual_exclusion(
            pure_box, x_interval=["49/100", "51/100"],
            q_upper_by_kernel=["0", "0", "0"], max_candidates=1,
        ),
        "complex_proposer": propose_complex_matrix_rational_dual_exclusion(
            pure_box, x_interval=["49/100", "51/100"],
            q_upper_by_kernel=["0", "0", "0"],
        ),
    }

    out_dir.mkdir(parents=True, exist_ok=False)
    summary_rows = []
    for case_id, result in cases.items():
        if result.get("certificate_check"):
            phi = result["certificate_check"]["max_phi_upper_exact"]
            denominator = result["candidate_denominator"]
        else:
            phi = result.get("max_phi_upper_exact", result.get("best_admissible_phi_upper_exact"))
            denominator = result.get("candidate_denominator", {
                "planned": 1, "valid": int(result.get("certificate_admissible", False)),
                "failed": int(not result.get("certificate_admissible", False)), "abstained": 0,
                "evaluated": 1, "early_certificate_stop": 0, "budget_stop": 0,
            })
        summary_rows.append({
            "case_id": case_id,
            "status": result["status"],
            "phi_complex_exact": phi,
            "phi_complex_float_for_plot": float(Fraction(phi)) if phi is not None else None,
            "candidate_denominator": denominator,
        })

    fig, (ax, ax_den) = plt.subplots(1, 2, figsize=(13.0, 5.4))
    plot_rows = summary_rows[:6]
    labels = [row["case_id"].replace("_", "\n") for row in plot_rows]
    values = [row["phi_complex_float_for_plot"] for row in plot_rows]
    colors = ["#4b8f57" if row["status"] == "CERTIFIED_EXCLUSION" else "#c99035"
              for row in plot_rows]
    positions = list(range(len(plot_rows)))
    ax.bar(positions, [value if value is not None else 0 for value in values],
           color=colors, edgecolor="black", linewidth=0.5, width=0.62)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(positions, labels, fontsize=8)
    ax.set_ylabel("Exact complex dual pairing (float view)")
    ax.set_title("Complex-Hermitian F-lane witness checks", pad=10)
    for index, row in enumerate(plot_rows):
        if row["phi_complex_exact"] is not None:
            value = values[index]
            ax.annotate(row["phi_complex_exact"], (index, value), xytext=(0, 7),
                        textcoords="offset points", ha="center", fontsize=8)
    ax.text(0.02, 0.02, "strictly below 0: exclude; zero or above: retain",
            transform=ax.transAxes, fontsize=8)

    proposer_rows = [cases["candidate_cap"], cases["complex_proposer"]]
    proposer_labels = ["cap=1", "full compact\ndictionary"]
    bottom = [0, 0]
    for key, label, color in (
        ("valid", "admissible checked", "#4b8f57"),
        ("failed", "failed/abstained check", "#bb5a5a"),
        ("abstained", "unvisited", "#b8b8b8"),
    ):
        counts = [row["candidate_denominator"][key] for row in proposer_rows]
        ax_den.bar([0, 1], counts, bottom=bottom, color=color, label=label,
                   edgecolor="white", linewidth=0.4)
        bottom = [left + right for left, right in zip(bottom, counts)]
    ax_den.set_xticks([0, 1], proposer_labels)
    ax_den.set_ylabel("planned exact candidates (3 each)")
    ax_den.set_title("Budget and early-stop denominators")
    ax_den.legend(fontsize=8)
    fig.suptitle("Realification: Tr(R(Z)R(M)) = 2 Re Tr(Z†M)", y=1.02)
    fig.tight_layout()
    fig.savefig(out_dir / "complex_dual_outcomes.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    scenario_denominator = {"planned": 7, "valid": 7, "failed": 0, "abstained": 0}
    summary = {
        "schema": "wilson-f-complex-matrix-rational-dual-diagnostic-v1",
        "classification": "SYNTHETIC_EXACT_GAUSSIAN_RATIONAL_REALIFICATION_ONLY",
        "cases": cases,
        "scenario_rows": summary_rows,
        "scenario_denominator": scenario_denominator,
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "trace_normalization": "realified pairing = 2 * complex pairing; report stores complex pairing",
        "text_flow": (
            "complex-Hermitian Re/Im rational boxes -> exact block-aware realification -> duplicate each "
            "physical q/lambda diagonal -> exact real PSD and Bernstein q checks -> divide pairing by two "
            "-> strict negative excludes; zero, unproved, or unvisited regions remain retained"
        ),
        "limitations": [
            "entrywise Re/Im outer boxes preserve Hermitian conjugacy but may lose cross-entry and repeated-block correlations, making bounds conservative",
            "the complex proposer has only three compact real/phase-rotated candidates; it is not the 1276-point expanded real dictionary rotated over a complete complex search",
            "no de Casteljau subdivision is implemented; a failed sufficient Bernstein PSD proof retains the full x cell",
            "all inputs are exact synthetic rational fixtures, not Wilson matrix bytes or simultaneous coverage receipts",
            "no thermal/mixed contamination bounds, matched Nt pair, or force error budget is certified",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    with (out_dir / "complex_cases.csv").open("w", encoding="utf-8") as stream:
        stream.write("case_id,status,phi_complex_exact,planned,valid,failed,abstained,evaluated,early_stop,budget_stop\n")
        for row in summary_rows:
            denom = row["candidate_denominator"]
            stream.write(
                f"{row['case_id']},{row['status']},{row['phi_complex_exact'] or ''},"
                f"{denom['planned']},{denom['valid']},{denom['failed']},{denom['abstained']},"
                f"{denom['evaluated']},{denom['early_certificate_stop']},{denom['budget_stop']}\n"
            )
    protocol = {
        "schema": "wilson-f-complex-matrix-rational-dual-protocol-v1",
        "entry_encoding": "each complex entry is {'re': exact rational or [lo,hi], 'im': exact rational or [lo,hi]}; floats rejected",
        "hermitian_contract": "diagonal imaginary interval exactly zero; lower triangle is the exact conjugate interval of the upper triangle",
        "realification": "R(A+iB)=[[A,-B],[B,A]]; block dual is permuted to [Re block0, Im block0, Re block1, Im block1] before checking",
        "pairing": "Tr(R(Z)R(M))=2 Re Tr(Z^dagger M); report divides exact realified pairing by two",
        "q_embedding": "q_U and lambda for each physical kernel are duplicated into Re and Im diagonal slots, not counted as new kernels",
        "exclusion_rule": "exact full-cell Bernstein q-PSD sufficient proof and strictly negative exact complex pairing upper bound",
        "failure_rule": "non-Hermitian input, invalid x cell, failed sufficient PSD proof, zero margin, or unvisited candidate cannot exclude",
        "candidate_dictionary": "compact real witnesses plus a single exact diagonal kernel-2 phase i rotation; three unique candidates after de-duplication",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = """# F-lane exact complex-Hermitian dual: synthetic CPU diagnostic

**Synthetic method evidence only. No production Wilson matrices, sealed inputs,
or coverage receipts were read. `physical_score=null`; F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

Each complex matrix entry is an object with exact rational `re` and `im`
components. Interval endpoints are allowed componentwise. The reader enforces a
zero diagonal imaginary part and exact conjugacy between upper and lower
triangles. It maps `H=A+iB` to `R(H)=[[A,-B],[B,A]]`. A two-block dual is
permuted to the checker layout `[Re block0, Im block0, Re block1, Im block1]`;
without this permutation, the polynomial q block would mix the real/imaginary
sector with the moment block index.

The trace identity is
`Tr(R(Z) R(M)) = 2 Re Tr(Z^dagger M)`. The returned `max_phi_upper_exact` is
the complex pairing, while `max_phi_upper_exact_realified` carries the value
before dividing by two. Each kernel-indexed q/lambda diagonal is duplicated in
the real and imaginary slots. That is one physical constraint per kernel, not
six independent kernel bounds.

The finite exact proposer has three unique witnesses: two compact real
witnesses and a phase-rotated cross-channel witness with an imaginary entry.
Results include a pure-imaginary cross-channel exclusion, an interval with
`Im M2[0,1] in [1/20,1/10]`, the q-multiplier exclusion, a zero-margin retained
cell, a positive spectral node retained, and candidate cap/early-stop controls.
The figure plots complex-pairing margins against zero and separately shows
checked versus unvisited candidates.

![Complex-Hermitian synthetic dual margins and candidate counts](complex_dual_outcomes.png)

Text flow: `Hermitian Re/Im interval box -> block-aware exact realification ->
duplicated q diagonals -> exact PSD/Bernstein checks -> divide pairing by two ->
strict negative excludes; otherwise retain or abstain`. Exact values, scenario
denominators, source hashes and artifact hashes are listed in the sibling
JSON/CSV files.

The three-candidate complex dictionary is deliberately small and incomplete;
it does not rotate the 1276-point real dictionary over a full complex family.
Entrywise boxes can lose correlations and widen bounds. No de Casteljau
subdivision is implemented, so a failed Bernstein sufficient proof retains the
full cell. No production q/thermal/mixed contamination receipt, matched
`Nt=16/32` matrices, joint coverage, positive reference-force bound or force
error budget is present. The existing real proposer remains the broader finite
search path.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = (
        "README.md", "complex_dual_outcomes.png", "complex_cases.csv",
        "protocol.json", "summary.json", "source_hashes.json",
    )
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n"
    )
    return summary


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
