"""Synthetic union-of-mass-subintervals diagnostic for D06 F0 enclosures."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.d06_reference_f0_robust import reference_box_shared_mean_envelopes
from tasks.optimize_gaussian.d06_reference_f0_union import (
    periodic_pp_mass_subinterval_scale_box,
    union_box_reference_envelopes,
)


DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_reference_f0_union_outward_20261202_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/d06_reference_f0_union_diagnostic.py",
    "tasks/optimize_gaussian/d06_reference_f0_union.py",
    "tasks/optimize_gaussian/d06_reference_f0_robust.py",
    "tasks/optimize_gaussian/source_reader.py",
    "tasks/optimize_gaussian/evidence_adapter.py",
    "tests/test_optimize_d06_reference_f0_union.py",
    "tests/test_optimize_evidence_adapter.py",
)
TIMES = np.asarray([2, 3, 4, 5], dtype=np.int64)
NT = 16
MASS_INTERVAL = (0.1, 0.3)
REFERENCE_MASS = 0.2
DISCREPANCY = np.tile([0.98, 1.02], (4, 1))
PARTITIONS = (1, 2, 4, 8, 16, 32)


def _shape(mass, t):
    return math.exp(-mass * t) + math.exp(-mass * (NT - t))


def _decimal_fraction(value: Fraction) -> Decimal:
    return Decimal(value.numerator) / Decimal(value.denominator)


def _shape_decimal(mass: float, t: int) -> Decimal:
    exact_mass = Fraction.from_float(float(mass))
    with localcontext() as ctx:
        ctx.prec = 240
        mass_decimal = _decimal_fraction(exact_mass)
        return (-mass_decimal * t).exp() + (-mass_decimal * (NT - t)).exp()


def _mass_boxes(partitions):
    edges = np.linspace(*MASS_INTERVAL, partitions + 1)
    return [periodic_pp_mass_subinterval_scale_box(
        [edges[index], edges[index + 1]], nt=NT, times=TIMES,
        f0_hat=np.asarray([_shape(REFERENCE_MASS, int(t)) for t in TIMES]),
        discrepancy_multipliers=DISCREPANCY,
    ) for index in range(partitions)]


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(out_dir: Path = DEFAULT_OUT):
    rng = np.random.default_rng(313)
    q = rng.uniform(0.65, 1.9, size=(6, 3, 4))
    table = []
    all_boxes = {}
    for partitions in PARTITIONS:
        boxes = _mass_boxes(partitions)
        all_boxes[partitions] = boxes
        envelope = union_box_reference_envelopes(q, f0_scale_boxes=boxes)
        table.append({
            "mass_subintervals": partitions,
            "slsqp_contrast_lower": envelope["shared_reference_contrast_lower"]["same_budget_slsqp"],
            "chebyshev_contrast_lower": envelope["shared_reference_contrast_lower"]["degree4_chebyshev"],
            "joint_margin_lower": min(envelope["shared_reference_contrast_lower"].values()),
            "max_scale_box_width_by_time": np.max(
                np.asarray([box[:, 1] - box[:, 0] for box in boxes]), axis=0,
            ).tolist(),
            "positive_denominator_witness_candidates": envelope[
                "positive_denominator_witness_candidates"
            ],
        })

    reference = np.asarray([_shape(REFERENCE_MASS, int(t)) for t in TIMES])
    hull_boxes = all_boxes[PARTITIONS[-1]]
    hull = np.column_stack((
        np.min(np.asarray([box[:, 0] for box in hull_boxes]), axis=0),
        np.max(np.asarray([box[:, 1] for box in hull_boxes]), axis=0),
    ))
    coarse = reference_box_shared_mean_envelopes(q, f0_scale_bounds=hull)
    dense_masses = np.linspace(*MASS_INTERVAL, 2001)
    scale_curve = np.asarray([
        [_shape(float(mass), int(t)) / reference[index]
         for index, t in enumerate(TIMES)] for mass in dense_masses
    ])
    dense_coverage = True
    boxes_32 = all_boxes[32]
    mass_edges = np.linspace(*MASS_INTERVAL, 33)
    with localcontext() as ctx:
        ctx.prec = 240
        for mass in np.linspace(*MASS_INTERVAL, 201):
            index = min(int(np.searchsorted(mass_edges, mass, side="right") - 1), 31)
            for j, time in enumerate(TIMES):
                shape = _shape_decimal(float(mass), int(time))
                denominator = _decimal_fraction(Fraction.from_float(float(reference[j])))
                for discrepancy in DISCREPANCY[j]:
                    scale = (
                        shape / denominator
                        * _decimal_fraction(Fraction.from_float(float(discrepancy)))
                    )
                    dense_coverage &= (
                        Decimal.from_float(float(boxes_32[index][j, 0])) <= scale
                        <= Decimal.from_float(float(boxes_32[index][j, 1]))
                    )

    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "partition_summary.csv").open("w", encoding="utf-8") as stream:
        stream.write("mass_subintervals,slsqp_contrast_lower,chebyshev_contrast_lower,joint_margin_lower,"
                     "max_width_t2,max_width_t3,max_width_t4,max_width_t5\n")
        for row in table:
            stream.write(
                f"{row['mass_subintervals']},{row['slsqp_contrast_lower']:.17g},"
                f"{row['chebyshev_contrast_lower']:.17g},{row['joint_margin_lower']:.17g},"
                + ",".join(f"{value:.17g}" for value in row["max_scale_box_width_by_time"])
                + "\n"
            )
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), constrained_layout=True)
    x = np.asarray(PARTITIONS)
    slsqp = np.asarray([row["slsqp_contrast_lower"] for row in table])
    cheb = np.asarray([row["chebyshev_contrast_lower"] for row in table])
    axes[0].plot(x, slsqp, "o-", label="Trainable-W vs SLSQP")
    axes[0].plot(x, cheb, "s-", label="Trainable-W vs degree-4 Chebyshev")
    axes[0].axhline(0.0, color="black", linewidth=0.9)
    axes[0].axhline(coarse["shared_reference_contrast_lower"]["same_budget_slsqp"],
                    color="#377eb8", linestyle=":", linewidth=1.1,
                    label="single product-hull box (SLSQP)")
    axes[0].axhline(coarse["shared_reference_contrast_lower"]["degree4_chebyshev"],
                    color="#ff7f00", linestyle=":", linewidth=1.1,
                    label="single product-hull box (Chebyshev)")
    axes[0].set_xscale("log", base=2)
    axes[0].set_xticks(x, [str(value) for value in x])
    axes[0].set_xlabel("number of mass subinterval boxes")
    axes[0].set_ylabel("worst shared-reference contrast lower envelope")
    axes[0].set_title("Union outer-box refinement")
    axes[0].legend(fontsize=7)
    widths = np.asarray([row["max_scale_box_width_by_time"] for row in table])
    for j, t in enumerate(TIMES):
        axes[1].plot(x, widths[:, j], "o-", label=f"t={int(t)}")
    axes[1].set_xscale("log", base=2)
    axes[1].set_yscale("log")
    axes[1].set_xticks(x, [str(value) for value in x])
    axes[1].set_xlabel("number of mass subinterval boxes")
    axes[1].set_ylabel("largest segment-box width in f0_true/f0_hat")
    axes[1].set_title("Time-dependent box width shrinks with refinement")
    axes[1].legend(title="time", fontsize=8)
    fig.suptitle("D06 F0 mass-union enclosure — synthetic q and PP shape")
    fig.savefig(out_dir / "mass_union_enclosure.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "optimize-d06-reference-f0-union-diagnostic-v2",
        "classification": "SYNTHETIC_MASS_UNION_OUTER_BOX_ONLY",
        "nt": NT,
        "times": TIMES.tolist(),
        "mass_interval": list(MASS_INTERVAL),
        "reference_mass": REFERENCE_MASS,
        "discrepancy_multipliers": DISCREPANCY.tolist(),
        "q_shape": list(q.shape),
        "partitions": table,
        "single_hull_box_contrast_lower": coarse["shared_reference_contrast_lower"],
        "dense_mass_curve_and_discrepancy_boundary_covered_by_32_boxes": dense_coverage,
        "dense_coverage_oracle": "201 masses x four times x discrepancy endpoints; 240-digit Decimal",
        "mass_subinterval_denominator": {
            "planned": sum(PARTITIONS), "valid": sum(PARTITIONS), "failed": 0, "abstained": 0,
        },
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "alpha_reference": 0.01,
        "arithmetic_contract": (
            "exact dyadic binary64 inputs; 120-digit Decimal.exp rounded-nearest "
            "expanded to adjacent Decimal values; directed quotient/product; "
            "outward binary64 endpoints"
        ),
        "physical_score": None,
        "certified": False,
        "limitations": [
            "the mass interval and q matrix are synthetic and do not define a calibrated confidence set",
            "the arithmetic enclosure does not validate the physical mass set, PP normalization, or discrepancy receipt",
            "the union boxes are a deterministic geometric cover only; alpha_reference is not earned here",
            "the immutable reader synthetic schema path is tested, but no production confidence-set bytes or score chain were validated",
            "no production solver, GPU, sealed input, or physical score was accessed",
        ],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    protocol = {
        "schema": "optimize-d06-reference-f0-union-protocol-v2",
        "reference_shape": "f0(t;m)=exp(-m*t)+exp(-m*(Nt-t))",
        "monotonicity_domain": "m>0, 0<t<Nt",
        "f0_hat_mass": REFERENCE_MASS,
        "mass_interval": list(MASS_INTERVAL),
        "mass_partitions": list(PARTITIONS),
        "times": TIMES.tolist(),
        "Nt": NT,
        "discrepancy_multipliers": DISCREPANCY.tolist(),
        "estimand": "q-only frozen-map bounded block risk with shared f0 over blocks",
        "diagnostic_data": "seed=313 synthetic q values and analytic synthetic PP mass profile",
        "outward_arithmetic": (
            "canonical binary64 inputs as exact dyadic rationals; 120-digit Decimal.exp "
            "correctly rounded nearest value expanded to adjacent Decimal endpoints; "
            "directed quotient/product and outward binary64 conversion"
        ),
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    source_hashes = {name: _sha(ROOT / name) for name in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(
        json.dumps({"sources": source_hashes}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    snapshot = out_dir / "source_snapshot"
    snapshot.mkdir(exist_ok=True)
    for name in SOURCE_PATHS:
        (snapshot / name.replace("/", "__")).write_bytes((ROOT / name).read_bytes())
    readme = """# D06 periodic PP mass-subinterval union diagnostic

**Classification:** synthetic geometric outer-box diagnostic only. `physical_score=null`; no candidate-blind reference bytes, sealed data, GPU, or production score was read.

![Mass-union contrast and box-width diagnostics](mass_union_enclosure.png)

For positive mass `m` and `0<t<Nt`, the periodic PP shape `exp(-m t)+exp(-m(Nt-t))` decreases with `m`, so each mass subinterval maps to a per-time scale interval. Multiplying by the declared positive discrepancy intervals gives an outer product box for that subinterval. A finite union of these boxes covers the curve plus discrepancy. The reducer runs the existing exact shared-reference `Fraction` envelope in every box and takes the minimum across boxes. Since this union is a superset of the correlated curve, the minimum is a conservative lower bound. Refining the mass partition can shrink the box cover while keeping the union.

Text flow: `synthetic candidate-blind mass interval [0.1,0.3] -> outward PP profile and multiplicative discrepancy boxes -> 1/2/4/8/16/32 subinterval union -> 240-digit Decimal dense-curve cross-check -> exact shared-f0 robust contrast per box -> minimum over union -> compare with one coarse product-hull box`.

The current plot uses six synthetic paired rows with `q` generated from seed 313. It shows how a mass-curve union cover can recover some of the conservatism of one four-time product hull. This is not empirical calibration. Arithmetic now treats binary64 endpoints as exact dyadic rationals, evaluates `Decimal.exp` at 120 digits in correctly-rounded nearest mode, expands each value to adjacent Decimal endpoints, directs every quotient/product, and rounds returned binary64 endpoints outward. The [Python 3.13 Decimal documentation](https://docs.python.org/3.13/library/decimal.html#decimal.Decimal.exp) specifies correctly-rounded `exp`. This encloses the stated arithmetic operation; it does not establish that the mass interval, PP normalization, or discrepancy model covers the physical reference. The immutable reader accepts a separately reviewed finite union of product boxes and routes it to the one-radius union reducer; tests use synthetic fixture bytes and do not validate any production receipt. Keep the task `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce with `python tasks/optimize_gaussian/d06_reference_f0_union_diagnostic.py`.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_paths = [
        "README.md", "mass_union_enclosure.png", "partition_summary.csv",
        "protocol.json", "source_hashes.json", "summary.json",
        *[f"source_snapshot/{name.replace('/', '__')}" for name in SOURCE_PATHS],
    ]
    artifacts = {name: _sha(out_dir / name) for name in artifact_paths}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.out), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
