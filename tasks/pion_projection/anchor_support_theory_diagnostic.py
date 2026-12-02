"""Show which anchor-ratio support claims follow from positivity alone."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/anchor_support_theory_20261203_v2"
TEMPORAL_EXTENT = 16
MASS_SUPPORT = (0.1, 3.0)
SOURCE_PATHS = (
    "tasks/pion_projection/anchor_support_theory_diagnostic.py",
    "tasks/pion_projection/anchor_scalar_reader.py",
    "tasks/pion_projection/anchor_nonlinear_bridge.py",
    "tasks/pion_projection/bounded_block_risk_contract_v1.json",
    "tasks/pion_projection/bounded_block_risk_contract_v1.md",
    "tests/test_pion_anchor_support_theory.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def one_state_correlator(energy: float, time: int, *, amplitude: float = 1.0) -> float:
    """A positive periodic single-state correlator on T=16."""
    if not np.isfinite(energy) or energy < 0.0 or not np.isfinite(amplitude) or amplitude <= 0.0:
        raise ValueError("energy must be finite/nonnegative and amplitude finite/positive")
    if not isinstance(time, int) or isinstance(time, bool) or not 0 <= time < TEMPORAL_EXTENT:
        raise ValueError("time must be an integer in [0,15]")
    return float(amplitude * (np.exp(-energy * time) + np.exp(-energy * (TEMPORAL_EXTENT - time))))


def anchor_ratio_from_correlator(energy: float) -> float:
    values = [one_state_correlator(energy, time) for time in range(TEMPORAL_EXTENT)]
    folded = [0.5 * (values[t] + values[TEMPORAL_EXTENT - t])
              for t in range(1, TEMPORAL_EXTENT // 2)]
    return (folded[2] + folded[4]) / (2.0 * folded[3])


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    mass = np.linspace(0.0, 6.0, 601)
    ratio = np.cosh(mass)
    lower_ratio, upper_ratio = np.cosh(MASS_SUPPORT)
    energies = [0.0, 0.1, 3.0, 4.0, 6.0]
    point_rows = []
    for energy in energies:
        observed_ratio = anchor_ratio_from_correlator(energy)
        exact_ratio = float(np.cosh(energy))
        point_rows.append({
            "single_state_energy": energy,
            "ratio_from_periodic_correlator": observed_ratio,
            "cosh_energy": exact_ratio,
            "effective_mass": float(np.arccosh(observed_ratio)),
            "inside_frozen_mass_support": bool(
                MASS_SUPPORT[0] <= np.arccosh(observed_ratio) <= MASS_SUPPORT[1]
            ),
        })

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, ax = plt.subplots(figsize=(8.6, 4.8), constrained_layout=True)
    ax.plot(mass, ratio, color="#245b85", lw=2.2, label=r"$r_4=\cosh(E)$")
    ax.axvspan(*MASS_SUPPORT, color="#58a65c", alpha=0.16,
               label="frozen map support: effective mass [0.1, 3]")
    ax.axhspan(lower_ratio, upper_ratio, color="#58a65c", alpha=0.10)
    ax.axhline(lower_ratio, color="#438547", ls="--", lw=1)
    ax.axhline(upper_ratio, color="#438547", ls="--", lw=1)
    ax.scatter([0.0, 0.1, 3.0, 4.0, 6.0], [np.cosh(x) for x in energies],
               color="#b24d3f", s=28, zorder=3)
    ax.annotate(r"$E=0$: $r=1$ (below lower support)",
                xy=(0, 1), xytext=(0.55, 18.0), arrowprops={"arrowstyle": "->"}, fontsize=9)
    ax.annotate(r"$E=4$: $r=\cosh4>\cosh3$",
                xy=(4, np.cosh(4)), xytext=(3.1, 40), arrowprops={"arrowstyle": "->"}, fontsize=9)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 210)
    ax.set_xlabel(r"single-state energy $E$ (lattice units)")
    ax.set_ylabel(r"anchor ratio $r_4=[C_f(3)+C_f(5)]/[2C_f(4)]$")
    ax.set_title("Positivity and T=16 periodicity do not imply [0.1, 3] support")
    ax.legend(loc="upper left", fontsize=8)
    fig.savefig(out_dir / "anchor_ratio_support.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "pion-anchor-support-theory-diagnostic-v1",
        "classification": "ANALYTIC_COUNTEREXAMPLE_AND_SYNTHETIC_CURVE_ONLY",
        "formula": "C_f(t)=A*(exp(-E*t)+exp(-E*(16-t))); r_4=(C_f(3)+C_f(5))/(2*C_f(4))=cosh(E)",
        "frozen_map_mass_support": list(MASS_SUPPORT),
        "frozen_map_ratio_support": [float(lower_ratio), float(upper_ratio)],
        "point_checks": point_rows,
        "denominator": {"planned": len(point_rows), "valid": len(point_rows), "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "inference": (
            "single-state positive periodic correlators satisfy the transfer positivity premise; "
            "E=0 falls below the selected lower bound and E>3 exceeds the selected upper bound, "
            "so positivity and temporal periodicity alone imply no finite support [0.1,3]"
        ),
        "selected_policy": {
            "support_is_derived_from_kappa_or_geometry": False,
            "observed_extrema_may_define_support": False,
            "clip_out_of_support_states": False,
            "out_of_support_or_invalid_planned_state": "ABSTAIN_WITH_PLANNED_DENOMINATOR_RETAINED",
            "support_receipt": "deterministic, full-plan, source-bound proof required",
            "alpha_A": 0.01,
            "additional_spectral_and_alignment_bounds": "must be deterministic; stochastic bounds require a versioned alpha allocation",
        },
        "physical_score": None,
        "certified": False,
        "text_flow": (
            "positive periodic single-state C_f(t) -> exact r_4=cosh(E) -> "
            "compare E=0 and E>3 to frozen [0.1,3] map domain -> "
            "support is a chosen analysis domain, not a consequence of positivity/T=16 -> "
            "require deterministic full-plan support receipt or abstain"
        ),
        "limitations": [
            "this is a mathematical positive-transfer counterexample, not a measured Wilson spectrum",
            "the plot does not establish that the actual S16T16 ensemble has any listed energy",
            "no correlators, gauge fields, sealed split, GPU, QUDA, or external support receipt were read",
            "the current [0.1,3] domain remains frozen by protocol but is not physically authenticated",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (out_dir / "protocol.json").write_text(json.dumps({
        "schema": "pion-anchor-support-theory-protocol-v1",
        "temporal_extent": TEMPORAL_EXTENT,
        "mass_support": list(MASS_SUPPORT),
        "energies_for_identity_check": energies,
        "physical_input": False,
        "source_paths": list(SOURCE_PATHS),
    }, indent=2, sort_keys=True) + "\n")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    readme = """# Pion anchor-ratio support: analytic boundary check

**Analytic positive-transfer counterexample and curve only. This is not a measured Wilson spectrum. No Pion correlator, gauge field, sealed split, GPU/QUDA, or external support receipt was read. `physical_score=null`.**

For a positive one-state periodic correlator on `T=16`,
`C_f(t)=A[exp(-E t)+exp(-E(16-t))]`. It obeys the exact recurrence
`[C_f(t-1)+C_f(t+1)]/(2 C_f(t))=cosh(E)`, so the fixed `t=4` anchor map
returns `m_eff=E`. This model satisfies positivity and periodicity at every
`E>=0`. At `E=0`, its ratio is 1 and falls below `cosh(0.1)`; at `E=4`, its
ratio is greater than `cosh(3)`. Arbitrarily large `E` gives arbitrarily large
ratio. Therefore positivity and finite temporal extent alone do not prove the
protocol's `[0.1,3]` effective-mass support.

![Anchor ratio support counterexample](anchor_ratio_support.png)

The selected `[0.1,3]` range remains a predeclared analysis domain; it is not
derived from `kappa=0.14`, the `16^3x16` geometry, or the observed sample. Keep
no-clipping behavior. Every planned anchor state must be finite, have positive
`u=C_fold(4)` and `v=[C_fold(3)+C_fold(5)]/2`, and lie inside a deterministic,
source-bound full-plan support receipt. Any invalid or out-of-domain state
causes the anchor route to abstain while retaining the planned denominator.
Do not estimate support from observed extrema. Under the current alpha contract,
the `0.01` anchor budget covers the random mean-box event; support, spectral-bias
and target-alignment bounds must be deterministic. If any of those bounds is
stochastic, version the contract and allocate its error probability before
reading anchor data.

Text flow: `positive periodic single-state model -> exact cosh ratio -> lower
and upper support counterexamples -> classify [0.1,3] as protocol domain only
-> require full-plan deterministic support receipt or ABSTAIN`.
"""
    (out_dir / "README.md").write_text(readme)
    names = ("README.md", "anchor_ratio_support.png", "summary.json", "protocol.json", "source_hashes.json")
    hashes = {name: _sha256(out_dir / name) for name in names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": hashes}, indent=2, sort_keys=True) + "\n",
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
