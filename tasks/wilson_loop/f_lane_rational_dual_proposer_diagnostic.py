"""Run small synthetic exact-rational proposal and budget-stop scenarios."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fractions import Fraction

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.wilson_loop.f_lane_rational_dual_certificate import verify_rational_dual_exclusion
from tasks.wilson_loop.f_lane_rational_dual_proposer import propose_rational_dual_exclusion


DEFAULT_OUT = ROOT / "tasks/wilson_loop/f_lane_rational_dual_proposer_20261203_v3"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_rational_dual_proposer.py",
    "tasks/wilson_loop/f_lane_rational_dual_proposer_diagnostic.py",
    "tasks/wilson_loop/f_lane_rational_dual_certificate.py",
    "tests/test_wilson_f_lane_rational_dual_proposer.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    cases = {
        "known_incompatible": propose_rational_dual_exclusion(
            [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
            x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        ),
        "positive_ground_node": propose_rational_dual_exclusion(
            [["1/5", "1/5"], ["1/25", "1/25"], ["1/125", "1/125"]],
            x_interval=["1/5", "1/5"], q_upper_at_t5="1/2",
        ),
        "budget_stop": propose_rational_dual_exclusion(
            [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
            x_interval=["1/10", "1/5"], q_upper_at_t5="1", max_candidates=1,
        ),
    }

    out_dir.mkdir(parents=True, exist_ok=False)
    rows = []
    for name, result in cases.items():
        exact = (result.get("certificate", {}).get("max_pairing_upper_exact")
                 or result.get("best_max_pairing_upper_exact"))
        rows.append({
            "case_id": name,
            "status": result["status"],
            "certified_exclusion": result["certified_exclusion"],
            "best_max_pairing_upper_exact": exact,
            "best_max_pairing_upper_float_for_plot": (
                float(Fraction(exact)) if exact is not None else None
            ),
            "candidate_denominator": result["candidate_denominator"],
            "input_rejected": result.get("input_rejected", False),
        })

    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    labels = {
        "known_incompatible": "Known incompatible\nEXCLUDED",
        "positive_ground_node": "Positive ground node\nRETAINED",
        "budget_stop": "Candidate cap\nBUDGET STOP",
    }
    names = [
        f"{labels[row['case_id']]}\n"
        f"{row['candidate_denominator']['evaluated']}/"
        f"{row['candidate_denominator']['planned']} evaluated"
        for row in rows
    ]
    values = [row["best_max_pairing_upper_float_for_plot"] or 0.0 for row in rows]
    colors = ["#4b8f57" if row["certified_exclusion"] else "#c99035" for row in rows]
    positions = list(range(len(rows)))
    ax.bar(positions, values, color=colors, edgecolor="black", linewidth=0.5, width=0.62)
    ax.axhline(0.0, color="black", linewidth=1)
    ax.set_xticks(positions, names)
    ax.set_ylabel("Best exact maximum pairing (float view)")
    ax.set_title("F-lane rational dual search: strict negative is required to exclude", pad=10)
    ax.set_ylim(-0.40, 0.38)
    for index, row in enumerate(rows):
        if row["best_max_pairing_upper_exact"] is not None:
            if values[index] == 0.0:
                ax.scatter([index], [0.0], marker="D", s=34, color="#333333", zorder=4)
            ax.annotate(row["best_max_pairing_upper_exact"], (index, values[index]),
                        xytext=(0, 7 if values[index] >= 0 else -15),
                        textcoords="offset points", ha="center",
                        va="bottom" if values[index] >= 0 else "top", fontsize=8)
    fig.subplots_adjust(bottom=0.30, top=0.84)
    fig.savefig(out_dir / "proposal_outcomes.png", dpi=160)
    plt.close(fig)

    planned = sum(row["candidate_denominator"]["planned"] for row in rows)
    valid = sum(row["candidate_denominator"]["valid"] for row in rows)
    failed = sum(row["candidate_denominator"]["failed"] for row in rows)
    abstained = sum(row["candidate_denominator"]["abstained"] for row in rows)
    evaluated = sum(row["candidate_denominator"]["evaluated"] for row in rows)
    budget_stop = sum(row["candidate_denominator"]["budget_stop"] for row in rows)
    early_certificate_stop = sum(
        row["candidate_denominator"]["early_certificate_stop"] for row in rows
    )
    summary = {
        "schema": "wilson-f-rational-dual-proposer-diagnostic-v1",
        "classification": "SYNTHETIC_EXACT_RATIONAL_PROPOSER_AND_READER_ONLY",
        "cases": cases,
        "scenario_rows": rows,
        "aggregate_candidate_denominator": {
            "planned": planned,
            "valid": valid,
            "failed": failed,
            "abstained": abstained,
            "budget_stop": budget_stop,
            "early_certificate_stop": early_certificate_stop,
            "evaluated": evaluated,
        },
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "all_reports_are_physical": False,
        "physical_score": None,
        "text_flow": (
            "synthetic rational moment box -> finite rank-one/identity PSD dictionary -> "
            "exact verifier -> strict-negative certificate or unresolved retained -> "
            "early certificate stop and cap truncation are separately counted"
        ),
        "limitations": [
            "the finite dictionary is incomplete and no-certificate is not a feasibility proof",
            "the input box and q upper are synthetic and have no joint coverage receipt",
            "no Wilson measurement, Nt16/Nt32 pairing, contamination receipt, or force budget was used",
            "this does not construct the 3x3 matrix-moment proposer or outward node-cell checker",
        ],
        "candidate_count_semantics": (
            "abstained counts all untried dictionary candidates; early_certificate_stop and budget_stop "
            "partition these untried candidates by the observed stop cause"
        ),
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "wilson-f-rational-dual-proposer-protocol-v1",
        "dictionary_id": "rank1_integer_gram_plus_identity_relative_dyadics_v1",
        "coefficient_domain": "exact rationals",
        "acceptance_rule": "only exact reader result with max pairing < 0 excludes",
        "stop_count_rule": (
            "abstained=all untried candidates; early_certificate_stop is the allowed dictionary remainder "
            "after a strict certificate; budget_stop is the planned dictionary beyond max_candidates"
        ),
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    with (out_dir / "proposal_cases.csv").open("w", encoding="utf-8") as stream:
        stream.write(
            "case_id,status,certified_exclusion,best_max_pairing_upper_exact,planned,evaluated,"
            "valid,failed,abstained,early_certificate_stop,budget_stop\n"
        )
        for row in rows:
            denom = row["candidate_denominator"]
            stream.write(
                f"{row['case_id']},{row['status']},{str(row['certified_exclusion']).lower()},"
                f"{row['best_max_pairing_upper_exact'] or ''},{denom['planned']},"
                f"{denom['evaluated']},{denom['valid']},{denom['failed']},{denom['abstained']},"
                f"{denom['early_certificate_stop']},{denom['budget_stop']}\n"
            )
    readme = """# F-lane exact-rational finite-dictionary proposer

**Synthetic CPU method evidence only. No production Wilson matrices, sealed inputs, or physical force were read. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.**

The proposer enumerates nonzero PSD matrices formed from primitive rank-one
integer Gram vectors plus the identity, with dyadic relative scales between
`Z_B` and `Z_C`. The vacuous zero/zero pair is omitted. Each candidate is
passed to the existing exact `Fraction` verifier. Only a strict negative
maximum over all rational moment vertices and the entire rational `x` interval
returns `CERTIFIED_EXCLUSION`. The dictionary is incomplete: a search miss
never says the region is feasible.

The diagnostic has three text-described scenarios: (i) a synthetic incompatible
box for which the proposer finds a verified exclusion, (ii) a positive
ground-node point which remains unresolved, and (iii) the same incompatible
box with a one-candidate cap, where the unvisited dictionary is recorded as
`budget_stop` and the region stays unresolved. The diagnostic distinguishes
untested candidates left after a certificate (`early_certificate_stop`) from
candidates outside a configured cap (`budget_stop`). `abstained` counts all
untested candidates; these two stop counts partition that number in the
scenarios. Exact rational values and denominators are in `proposal_cases.csv`
and `summary.json`.

![Rational dual proposal outcomes](proposal_outcomes.png)

Text flow: `synthetic rational outer box -> finite exact PSD dictionary -> exact
reader validates every tried witness -> strict negative excludes; otherwise
retain full region -> distinguish early certificate stop from budget truncation`.

This does not verify a Wilson moment box's joint statistical coverage, `q`
upper bound, omitted-state/thermal/mixed contamination, matched `N_t=16/32`
source, or positive reference-force budget. It is not the larger `3x3`
matrix-moment proposer or an outward x-cell checker.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = (
        "README.md", "proposal_outcomes.png", "proposal_cases.csv",
        "protocol.json", "summary.json", "source_hashes.json",
    )
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n",
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
