"""Continuous reference-mass interval stress test on synthetic two-state signals."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.pion_projection.robust_score_mass_interval import (
    enclose_continuous_mass,
    risk_ratio_interval,
)


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tasks/pion_projection/robust_score_mass_interval_cpu_20261203_v1"
DOMAIN = ("0.30", "0.60")
CASES = (
    {"case_id": "inside_positive_excited", "ground_mass": 0.40,
     "local_ratio": 0.005, "candidate_ratio": 0.05},
    {"case_id": "boundary_positive_excited", "ground_mass": 0.30,
     "local_ratio": 0.005, "candidate_ratio": 0.05},
    {"case_id": "outside_positive_excited", "ground_mass": 0.70,
     "local_ratio": 0.005, "candidate_ratio": 0.05},
    {"case_id": "signed_cancellation", "ground_mass": 0.40,
     "local_ratio": 0.005, "candidate_ratio": -2.74059669},
)
SOURCE_PATHS = (
    "tasks/pion_projection/robust_score_mass_interval.py",
    "tasks/pion_projection/robust_score_mass_interval_diagnostic.py",
    "tests/test_pion_robust_score_mass_interval.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _sample_points(case: dict, count: int = 13) -> list[dict]:
    left, right = map(Decimal, DOMAIN)
    samples = []
    for i in range(count):
        with localcontext() as ctx:
            ctx.prec = 64
            mass = left + (right - left) * Decimal(i) / Decimal(count - 1)
        ratio = risk_ratio_interval(
            (mass, mass), ground_mass=case["ground_mass"],
            local_ratio=case["local_ratio"], candidate_ratio=case["candidate_ratio"],
        )
        samples.append({
            "mass": str(mass),
            "risk_ratio_interval": [str(ratio[0]), str(ratio[1])],
        })
    return samples


def run(out_dir: Path = OUT, *, max_cells: int = 1024, target_width: str = "0.05") -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite continuous-mass report: {out_dir}")
    results = {}
    for case in CASES:
        bounds = enclose_continuous_mass(
            ground_mass=case["ground_mass"], local_ratio=case["local_ratio"],
            candidate_ratio=case["candidate_ratio"], mass_domain=DOMAIN,
            target_ratio_width=target_width, max_cells=max_cells,
        )
        results[case["case_id"]] = {
            **case,
            **bounds,
            "point_sensitivity_samples": _sample_points(case),
        }

    cell_rows = []
    for case_id, row in results.items():
        unresolved = {(item[0], item[1]): item[2] for item in row["unresolved_mass_intervals"]}
        represented = set()
        for index, cell in enumerate(row["cell_enclosures"]):
            mass_interval = tuple(cell["mass_interval"])
            reason = unresolved.get(mass_interval, "")
            represented.add(mass_interval)
            cell_rows.append({
                "case_id": case_id, "cell_index": index,
                "mass_lower": mass_interval[0], "mass_upper": mass_interval[1],
                "risk_ratio_lower": cell["risk_ratio"][0],
                "risk_ratio_upper": cell["risk_ratio"][1],
                "status": "UNRESOLVED" if reason else "ENCLOSED",
                "reason": reason,
            })
        for interval, reason in unresolved.items():
            if interval not in represented:
                cell_rows.append({
                    "case_id": case_id, "cell_index": "",
                    "mass_lower": interval[0], "mass_upper": interval[1],
                    "risk_ratio_lower": "", "risk_ratio_upper": "",
                    "status": "ABSTAINED", "reason": reason,
                })

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2), sharex=True, sharey=False)
    axes = axes.ravel()
    for axis, case in zip(axes, CASES):
        row = results[case["case_id"]]
        axis.axhline(1.0, color="#9B2C2C", linestyle="--", linewidth=1.2,
                     label="equal deterministic departure")
        for cell in row["cell_enclosures"]:
            lo, hi = map(float, cell["mass_interval"])
            low, high = map(float, cell["risk_ratio"])
            axis.vlines((lo + hi) / 2.0, max(low, 1e-10), max(high, 1e-10),
                        color="#176B78", linewidth=1.0)
        for unresolved in row["unresolved_mass_intervals"]:
            lo, hi = map(float, unresolved[:2])
            axis.axvspan(lo, hi, facecolor="#FEB2B2", edgecolor="#C53030",
                         hatch="///", alpha=0.38)
        samples = row["point_sensitivity_samples"]
        xs = [float(item["mass"]) for item in samples]
        ys = [(float(item["risk_ratio_interval"][0]) +
               float(item["risk_ratio_interval"][1])) / 2.0 for item in samples]
        axis.plot(xs, ys, "o", markersize=3.5, color="#1A202C",
                  label="point interval checks")
        axis.axvline(case["ground_mass"], color="#805AD5", linestyle=":", linewidth=1.1,
                     label="known true ground mass")
        axis.set_xlim(float(DOMAIN[0]), float(DOMAIN[1]))
        axis.set_yscale("log")
        axis.set_ylim(bottom=1e-10)
        axis.grid(True, alpha=0.2)
        envelope = row["global_risk_ratio_outer_enclosure"]
        if envelope:
            title = f"{case['case_id']}\nouter ratio [{envelope[0]}, {envelope[1]}]"
        else:
            title = f"{case['case_id']}\nouter ratio unresolved"
        axis.set_title(title, fontsize=9)
    for axis in axes[2:]:
        axis.set_xlabel("continuous reference mass m")
    for axis in axes[::2]:
        axis.set_ylabel("D(local; m) / D(candidate; m)")
    axes[0].legend(fontsize=7, loc="best")
    fig.suptitle("Continuous-mass interval bounds: noiseless synthetic departure only", y=1.01)
    fig.tight_layout()
    fig.savefig(out_dir / "continuous_mass_departure_intervals.png", dpi=170, bbox_inches="tight")
    plt.close(fig)

    cell_table = out_dir / "mass_cells.csv"
    fieldnames = ("case_id", "cell_index", "mass_lower", "mass_upper",
                  "risk_ratio_lower", "risk_ratio_upper", "status", "reason")
    with cell_table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(cell_rows)

    planned = len(CASES)
    valid = sum(row["outer_enclosure_complete"] for row in results.values())
    unresolved = planned - valid
    summary = {
        "schema": "pion-continuous-mass-noiseless-interval-stress-v1",
        "classification": "SYNTHETIC_NOISELESS_CONTINUOUS_MASS_INTERVAL_STRESS_ONLY",
        "certified": False,
        "certified_arithmetic": True,
        "physical_score": None,
        "domain": list(DOMAIN),
        "interval_arithmetic": {
            "type": "outward Decimal intervals with precision 64",
            "basic_operations": "ROUND_FLOOR lower endpoints and ROUND_CEILING upper endpoints",
            "exponential": "correctly rounded Decimal.exp enclosed by next_minus/next_plus",
            "signal_constants": "generated binary64 synthetic C(t) values frozen as exact Decimal.from_float values",
        },
        "estimand": "D(K;m)=mean_{t=1..4}(C_K(t)/(A_K(m)f(m,t))-1)^2; A is unweighted least-squares fit on t=5..8",
        "estimand_warning": "This is only the noiseless amplitude-fit departure component. It excludes bootstrap variance, covariance weighting, dependent-block calibration, and is not statistics.risk() or the released v1 score.",
        "subdivision": {"max_cells_per_case": max_cells, "target_cell_ratio_width": target_width},
        "case_results": {
            case_id: {key: value for key, value in row.items() if key != "cell_enclosures"}
            for case_id, row in results.items()
        },
        "cell_table": "mass_cells.csv",
        "scenario_denominator": {
            "planned": planned, "valid": valid, "failed": 0, "abstained": unresolved,
            "unit": "synthetic spectrum x continuous-mass interval enclosure",
        },
        "cell_denominator": {
            "planned": len(cell_rows),
            "valid": sum(item["status"] == "ENCLOSED" for item in cell_rows),
            "failed": 0,
            "abstained": sum(item["status"] != "ENCLOSED" for item in cell_rows),
            "unit": "mass subinterval; every closed and unresolved interval is retained in mass_cells.csv",
        },
        "text_flow": (
            "frozen binary64 two-state synthetic signal -> continuous reference-mass interval -> "
            "outward amplitude-fit departure bounds -> adaptive bisection -> global union or abstain -> "
            "physical_score remains null"
        ),
        "limitations": [
            "not the full v1 variance-plus-bias risk and does not include bootstrap uncertainty",
            "synthetic reference mass domain is a sensitivity domain, not a jointly covered physical confidence set",
            "synthetic controls do not calibrate trajectory dependence or reference-shape coverage",
            "does not read PP/A4P or alter the v1 evaluator or any sealed split",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "pion-continuous-mass-noiseless-interval-protocol-v1",
        "domain": list(DOMAIN), "max_cells_per_case": max_cells,
        "target_cell_ratio_width": target_width,
        "cases": [{key: case[key] for key in ("case_id", "ground_mass", "local_ratio", "candidate_ratio")}
                  for case in CASES],
        "fit_windows": {"amplitude": [5, 6, 7, 8], "departure": [1, 2, 3, 4]},
        "formula": "D(K;m)=mean_{t=1..4}(C_K(t)/(A_K(m)f(m,t))-1)^2 with unweighted LS A on t=5..8",
        "noisy_bootstrap_variance_included": False,
        "physical_score": None,
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = f"""# Continuous reference-mass interval stress test

**Synthetic diagnostic only.** The calculation freezes binary64 values of a two-state periodic signal and encloses the noiseless amplitude-fit departure ratio over every reference mass in `{DOMAIN[0]}..{DOMAIN[1]}`. It uses 64-digit outward decimal interval arithmetic, adaptive bisection, and retains budget or denominator-sign subboxes.

![Continuous mass interval bounds](continuous_mass_departure_intervals.png)

Each thin teal segment encloses `D(local;m)/D(candidate;m)` over one mass subinterval; the red hatched spans are unresolved regions. The dashed horizontal line is equal departure, and the purple line is the known synthetic ground mass. Black points are separate point-interval checks. An unresolved panel has no global outer ratio reported.

The bounded deterministic component is `D(K;m)=mean_(t=1..4)(C_K(t)/(A_K(m) f(m,t))-1)^2`, with an **unweighted** least-squares amplitude fit over `t=5..8`. This excludes the bootstrap-variance term and covariance weighting in `statistics.risk()`; it is not the released v1 score and does not supply a calibrated confidence interval. Denominators: scenario cases `{planned}/{valid}/0/{unresolved}` (planned/valid/failed/abstained); every closed and unresolved mass cell is retained in `mass_cells.csv`, while `summary.json` keeps concise per-case summaries.

Text flow: `frozen synthetic two-state signal -> continuous mass interval -> outward amplitude/departure bounds -> bisection with all leaves retained -> unresolved denominator or exhausted budget abstains -> physical_score=null`. The synthetic domain is not a physical confidence set; no PP/A4P, production, validation, or sealed input was accessed, and v1 remains unchanged.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = (
        "README.md", "continuous_mass_departure_intervals.png", "mass_cells.csv", "protocol.json",
        "summary.json", "source_hashes.json",
    )
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--max-cells", type=int, default=1024)
    parser.add_argument("--target-width", default="0.05")
    args = parser.parse_args()
    print(json.dumps(run(args.output, max_cells=args.max_cells, target_width=args.target_width),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
