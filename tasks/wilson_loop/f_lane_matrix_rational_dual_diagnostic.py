"""Exact synthetic diagnostics for the real-symmetric 3x3 dual prototype."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    propose_matrix_rational_dual_exclusion,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/f_lane_matrix_rational_dual_20261203_v1"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_matrix_rational_dual.py",
    "tasks/wilson_loop/f_lane_matrix_rational_dual_diagnostic.py",
    "tests/test_wilson_f_lane_matrix_rational_dual.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _moment_sequence(off_diagonal: str = "0"):
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    half = [["1/2" if i == j else "0" for j in range(3)] for i in range(3)]
    quarter = [["1/4" if i == j else "0" for j in range(3)] for i in range(3)]
    eighth = [["1/8" if i == j else "0" for j in range(3)] for i in range(3)]
    second = [row[:] for row in quarter]
    second[0][1] = second[1][0] = off_diagonal
    return [identity, half, second, eighth]


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    cases = {
        "cross_channel": propose_matrix_rational_dual_exclusion(
            _moment_sequence("1/10"), x_interval=["49/100", "51/100"],
            q_upper_by_kernel=["0", "0", "0"],
        ),
        "q_multiplier": propose_matrix_rational_dual_exclusion(
            _moment_sequence(), x_interval=["7/10", "4/5"],
            q_upper_by_kernel=["0", "0", "0"],
        ),
        "positive_node": propose_matrix_rational_dual_exclusion(
            _moment_sequence(), x_interval=["9/20", "11/20"],
            q_upper_by_kernel=["0", "0", "0"],
        ),
        "budget_stop": propose_matrix_rational_dual_exclusion(
            _moment_sequence(), x_interval=["7/10", "4/5"],
            q_upper_by_kernel=["0", "0", "0"], max_candidates=1,
        ),
    }
    out_dir.mkdir(parents=True, exist_ok=False)
    rows = []
    for case_id, result in cases.items():
        if result.get("certificate_check"):
            upper = result["certificate_check"]["max_phi_upper_exact"]
        else:
            upper = result.get("best_admissible_phi_upper_exact")
        rows.append({
            "case_id": case_id,
            "status": result["status"],
            "certified_exclusion": result["certified_exclusion"],
            "phi_upper_exact": upper,
            "phi_upper_float_for_plot": float(Fraction(upper)) if upper is not None else None,
            "candidate_denominator": result["candidate_denominator"],
        })

    names = {
        "cross_channel": "Cross-channel\nEXCLUDED",
        "q_multiplier": "q multiplier\nEXCLUDED",
        "positive_node": "Positive node\nRETAINED",
        "budget_stop": "Candidate cap\nRETAINED",
    }
    labels = [
        f"{names[row['case_id']]}\n"
        f"{row['candidate_denominator']['evaluated']}/{row['candidate_denominator']['planned']} evaluated"
        for row in rows
    ]
    values = [row["phi_upper_float_for_plot"] or 0.0 for row in rows]
    colors = ["#4b8f57" if row["certified_exclusion"] else "#c99035" for row in rows]
    fig, ax = plt.subplots(figsize=(9.4, 5.0))
    positions = list(range(len(rows)))
    ax.bar(positions, values, color=colors, edgecolor="black", linewidth=0.5, width=0.62)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(positions, labels)
    ax.set_ylim(-0.24, 0.46)
    ax.set_ylabel("Supremum of exact dual pairing (float view)")
    ax.set_title("3x3 real-symmetric F-lane dual: synthetic exact checks", pad=10)
    for index, row in enumerate(rows):
        if row["phi_upper_exact"] is not None:
            if values[index] == 0:
                ax.scatter([index], [0], marker="D", s=32, color="#333333", zorder=4)
            ax.annotate(row["phi_upper_exact"], (index, values[index]),
                        xytext=(0, 7),
                        textcoords="offset points", ha="center",
                        va="bottom", fontsize=8)
    fig.subplots_adjust(bottom=0.28, top=0.86)
    fig.savefig(out_dir / "matrix_dual_outcomes.png", dpi=160)
    plt.close(fig)

    aggregate = {
        key: sum(row["candidate_denominator"][key] for row in rows)
        for key in ("planned", "valid", "failed", "abstained", "evaluated",
                    "early_certificate_stop", "budget_stop")
    }
    summary = {
        "schema": "wilson-f-matrix-rational-dual-diagnostic-v1",
        "classification": "SYNTHETIC_EXACT_REAL_RATIONAL_MATRIX_DUAL_ONLY",
        "cases": cases,
        "scenario_rows": rows,
        "aggregate_candidate_denominator": aggregate,
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "physical_score": None,
        "text_flow": (
            "synthetic real-symmetric 3x3 moment outer box -> finite rank-one dual dictionary -> exact PSD "
            "checks and full-cell Bernstein q proof -> exact multi-affine Phi supremum -> strict negative "
            "excludes; all other cells retained"
        ),
        "limitations": [
            "the finite dictionary contains only two predeclared rank-one patterns and is not complete",
            "the Bernstein PSD test is sufficient but not necessary; failure retains the cell",
            "only real-symmetric rational moments and duals are supported, not complex-Hermitian intervals",
            "no production Wilson matrices, joint coverage, contamination bounds, matched Nt pair, or force budget were used",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    with (out_dir / "matrix_cases.csv").open("w", encoding="utf-8") as stream:
        stream.write(
            "case_id,status,phi_upper_exact,planned,evaluated,valid,failed,abstained,"
            "early_certificate_stop,budget_stop\n"
        )
        for row in rows:
            denom = row["candidate_denominator"]
            stream.write(
                f"{row['case_id']},{row['status']},{row['phi_upper_exact'] or ''},"
                f"{denom['planned']},{denom['evaluated']},{denom['valid']},{denom['failed']},"
                f"{denom['abstained']},{denom['early_certificate_stop']},{denom['budget_stop']}\n"
            )
    protocol = {
        "schema": "wilson-f-matrix-rational-dual-protocol-v1",
        "matrix_size": 3,
        "number_domain": "exact rational strings or integers",
        "dual_dictionary": "cross-channel rank-one and kernel-1 q-multiplier rank-one patterns",
        "q_psd_check": "all exact principal-minor Bernstein coefficients nonnegative on x interval",
        "exclusion_rule": "exact multi-affine outer-box supremum of Phi is strictly negative",
        "failure_rule": "any unproved PSD or nonnegative pairing retains the full x cell",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = """# F-lane 3x3 real-symmetric rational dual prototype

**Synthetic CPU/theory evidence only. No production Wilson matrices or sealed inputs were read. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.**

The reader checks exact rational `3x3` moment boxes, exact PSD of real-symmetric
`6x6` dual matrices using every principal minor, and the q constraint over a
whole x interval. It proves the latter by mapping every principal-minor
polynomial of `V^T Z_B V-D` to Bernstein coefficients; nonnegative exact
coefficients are sufficient for PSD on the cell. It then maximizes `Phi` over
the full interval box using exact coefficient signs and both x endpoints.
Only a strict negative upper bound excludes the whole supplied cell.

The finite proposer has two declared rank-one Gram patterns. Results:

- Cross-channel fixture: `Phi_sup=-3/16`, excluded on `[49/100,51/100]`.
- q-multiplier fixture: `Phi_sup=-3/25`; `x^2-49/100` has nonnegative Bernstein
  coefficients on `[7/10,4/5]`, so the whole cell is excluded.
- Positive spectral control includes `x=1/2`; it remains retained. The q
  witness fails its full-cell PSD check and is counted as a failed candidate.
- A one-candidate cap leaves the second candidate unvisited and retains the
  entire cell. Early-certificate and cap counts are kept separately.

![Exact synthetic matrix dual outcomes](matrix_dual_outcomes.png)

Text flow: `real-symmetric rational moment box -> finite PSD Gram candidates
-> exact dual PSD and Bernstein q-cell checks -> exact Phi supremum -> strict
negative excludes; otherwise retain full cell`. Exact values, denominators,
and hashes are in the sibling CSV/JSON files.

This does not cover complex-Hermitian measured intervals, statistical joint
coverage, `q`/thermal/mixed contamination receipts, matched `Nt=16/32` data, or
the positive reference-force/error budget. The Bernstein condition is
sufficient but not necessary, so a failed Bernstein proof is an abstention,
not a claim that the matrix polynomial is non-PSD.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = (
        "README.md", "matrix_dual_outcomes.png", "matrix_cases.csv", "protocol.json", "summary.json",
        "source_hashes.json",
    )
    artifacts = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
