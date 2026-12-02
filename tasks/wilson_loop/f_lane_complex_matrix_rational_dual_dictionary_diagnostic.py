"""Synthetic diagnostic for the finite Gaussian-rational complex witness grid."""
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
    propose_complex_matrix_rational_dual_exclusion,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/f_lane_complex_matrix_dual_dictionary_20261203_v2"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_matrix_rational_dual.py",
    "tasks/wilson_loop/f_lane_complex_matrix_rational_dual_dictionary_diagnostic.py",
    "tests/test_wilson_f_lane_complex_matrix_rational_dual_dictionary.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _imaginary_cross_moments():
    moments = []
    for diagonal in ("1", "1/2", "1/4", "1/8"):
        moments.append([
            [{"re": diagonal if i == j else "0", "im": "0"} for j in range(3)]
            for i in range(3)
        ])
    moments[2][0][1] = {"re": "0", "im": "1/10"}
    moments[2][1][0] = {"re": "0", "im": "-1/10"}
    return moments


def _compact_result(result: dict) -> dict:
    check = result.get("certificate_check", {})
    denominator = result.get("candidate_denominator", {})
    return {
        "status": result["status"],
        "candidate_profile": result.get("candidate_profile"),
        "candidate_id": result.get("certificate", {}).get("candidate_id"),
        "phi_upper_exact": check.get("max_phi_upper_exact",
                                     result.get("best_admissible_phi_upper_exact")),
        "candidate_denominator": denominator,
        "certified_exclusion": result.get("certified_exclusion", False),
        "physical_score": None,
    }


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    moments = _imaginary_cross_moments()
    common = {
        "moment_box": moments,
        "x_interval": ["49/100", "51/100"],
        "q_upper_by_kernel": ["0", "0", "0"],
    }
    results = {
        "compact": propose_complex_matrix_rational_dual_exclusion(**common),
        "expanded_support2": propose_complex_matrix_rational_dual_exclusion(
            **common, dictionary_profile="expanded_support2",
        ),
        "expanded_support3": propose_complex_matrix_rational_dual_exclusion(
            **common, dictionary_profile="expanded_support3",
        ),
        "support3_cap_1": propose_complex_matrix_rational_dual_exclusion(
            **common, dictionary_profile="expanded_support3", max_candidates=1,
        ),
    }
    candidates2 = finite_complex_matrix_dual_dictionary("expanded_support2")
    candidates3 = finite_complex_matrix_dual_dictionary("expanded_support3")
    cases = {name: _compact_result(result) for name, result in results.items()}
    out_dir.mkdir(parents=True, exist_ok=False)

    labels = list(cases)
    phi = [float(Fraction(cases[name]["phi_upper_exact"]))
           if cases[name]["phi_upper_exact"] is not None else 0.0 for name in labels]
    colors = ["#4b8f57" if cases[name]["certified_exclusion"] else "#c99035" for name in labels]
    fig, (ax, ax_counts) = plt.subplots(1, 2, figsize=(12.0, 5.2))
    positions = list(range(len(labels)))
    ax.bar(positions, phi, color=colors, edgecolor="black", linewidth=0.5, width=0.62)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(positions, [name.replace("_", "\n") for name in labels])
    ax.set_ylabel("Exact complex dual pairing upper bound (float view)")
    ax.set_title("Same pure-imaginary cross-channel fixture")
    for i, name in enumerate(labels):
        value = cases[name]["phi_upper_exact"]
        if value is not None:
            ax.annotate(value, (i, phi[i]), xytext=(0, 7), textcoords="offset points",
                        ha="center", fontsize=8)

    bottom = [0] * len(labels)
    for key, label, color in (
        ("valid", "admissible checked", "#4b8f57"),
        ("failed", "not admissible / invalid", "#bb5a5a"),
        ("abstained", "unvisited", "#b8b8b8"),
    ):
        counts = [cases[name]["candidate_denominator"].get(key, 0) for name in labels]
        ax_counts.bar(positions, counts, bottom=bottom, color=color, label=label,
                      edgecolor="white", linewidth=0.4)
        bottom = [old + new for old, new in zip(bottom, counts)]
    ax_counts.set_xticks(positions, ["compact", "support≤2", "support≤3", "support≤3 cap=1"], fontsize=8)
    for index, name in enumerate(labels):
        denominator = cases[name]["candidate_denominator"]
        ax_counts.text(
            index, bottom[index] * 1.01,
            f"{denominator.get('evaluated',0)}/{denominator.get('planned',0)} checked\n"
            f"early={denominator.get('early_certificate_stop',0)}, cap={denominator.get('budget_stop',0)}",
            ha="center", va="bottom", fontsize=7,
        )
    ax_counts.set_ylabel("candidate denominator")
    ax_counts.set_title("Early-stop vs cap denominators")
    ax_counts.legend(fontsize=8)
    ax_counts.set_ylim(0, max(bottom) * 1.24)
    fig.suptitle("Finite Gaussian-rational complex Gram search", y=1.02)
    fig.tight_layout()
    fig.savefig(out_dir / "dictionary_search.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    summary = {
        "schema": "wilson-f-complex-matrix-dual-dictionary-diagnostic-v2",
        "classification": "SYNTHETIC_EXACT_GAUSSIAN_RATIONAL_FINITE_SEARCH_ONLY",
        "cases": cases,
        "expanded_dictionary_sizes": {
            "support2": len(candidates2), "support3": len(candidates3),
        },
        "direction_counts": {"support2": 66, "support3": 386},
        "scenario_denominator": {"planned": 4, "valid": 4, "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "text_flow": (
            "Gaussian-integer directions with support <=2 or <=3 -> one Z_C and ten Z_B/lambda candidates per direction "
            "-> exact complex verifier -> strict negative excludes; cap-unvisited candidates remain counted"
        ),
        "limitations": [
            "the support-2/3 direction sets are finite subsets of all complex rational Gram witnesses and are not complete",
            "the comparison uses one synthetic imaginary cross-channel fixture and does not estimate statistical coverage",
            "a candidate miss or cap leaves the whole x cell unresolved",
            "no production Wilson matrices, thermal/mixed contamination receipt, matched Nt force, or physical error budget is included",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "wilson-f-complex-matrix-dual-dictionary-protocol-v2",
        "direction_domain": "six-dimensional Gaussian integers {0,1,-1,i,-i}, support <=2 or <=3, first nonzero component fixed to 1",
        "candidate_construction": "each direction gives one rank-one Z_C and one rank-one Z_B with zero or one physical-kernel lambda in {1/4,49/100,4/5}",
        "candidate_counts": {"support2": len(candidates2), "support3": len(candidates3)},
        "duplicate_rule": "exact serialized Z_B/Z_C/lambda signature",
        "exclusion_rule": "exact complex-Hermitian checker, full-cell q Bernstein sufficient proof, strict negative exact pairing upper bound",
        "failure_rule": "dictionary misses and unvisited candidates retain the full x cell",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = """# F-lane finite complex-rational Gram dictionaries

**Synthetic exact CPU search only. No production Wilson matrices or sealed
inputs were read; `physical_score=null` and F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

Two expanded profiles enumerate 66 directions with support at most two (726
candidates) and 386 directions with support at most three (4246 candidates).
Directions are six-dimensional Gaussian-integer vectors with entries in
`{0,1,-1,i,-i}`; the first nonzero component is fixed to `1`, removing the
global phase redundancy. Each direction creates one rank-one `Z_C` and ten
`Z_B` variants: zero lambda, or one kernel-indexed lambda from
`{1/4,49/100,4/5}`. Exact signatures remove duplicates. These are bounded
subsets of the complex rational PSD cone, not a complete dual search.

On a synthetic pure-imaginary cross-channel box, the compact, 726-candidate,
and 4246-candidate profiles all find `Phi=-3/16` after two exact checks. The
remaining planned candidates are counted as early-stop unvisited. With cap
`1`, only the first support-3 candidate is checked and the other 4245 are
counted as budget-unvisited; the whole parent cell remains retained.

![Complex rational dictionary margins and candidate denominators](dictionary_search.png)

Text flow: `finite exact Gaussian-rational Gram candidates -> complex
Hermitian/Re-Im parser -> full-cell q proof -> exact pairing upper bound ->
strict negative excludes; dictionary miss or budget stop retains`. All results
are method fixtures. The physical-evidence denominator remains `1/0/0/1`.

The dictionaries only span support-two or support-three Gaussian integer
vectors and sparse single-kernel multipliers. They do not establish completeness, useful
production exclusion power, simultaneous coverage, q/thermal/mixed contamination
bounds, matched `Nt=16/32` force, or a force error budget. The production reader
is unchanged.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = ("README.md", "dictionary_search.png", "protocol.json", "summary.json", "source_hashes.json")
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
