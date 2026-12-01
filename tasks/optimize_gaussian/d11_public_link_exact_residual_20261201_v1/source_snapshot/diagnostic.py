"""Outward exact-dyadic link residual audit for pinned public Q0/Q2/Q8 files.

This is an Optimize D11 parser/arithmetic development diagnostic. It certifies
the stored binary64 components of the enumerated public spatial links only;
it does not certify source suitability, SU(3) determinant provenance, an
operator execution path, or any physical score.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    build_d11_fraction_certificate,
    _float_outward,
    certify_stored_link_residuals,
)
from tasks.optimize_gaussian.d11_public_config_smoke import CONTROL_POINTS
from tasks.wilson_loop.public_selected_config_audit import (
    AUDIT_CONFIGS,
    EXPECTED_CONFIGS,
    EXPECTED_SHAPE,
    safe_load_configuration,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d11_public_link_exact_residual_20261201_v1"
CHUNK_LINKS = 2048
SPATIAL_SHAPE = (16, 16, 16)
TIME_EXTENT = 32
VOLUME = math.prod(SPATIAL_SHAPE)
LINKS_PER_CONFIG = 3 * TIME_EXTENT * VOLUME
SOURCE_PATHS = {
    "diagnostic": "tasks/optimize_gaussian/d11_public_link_exact_residual_diagnostic.py",
    "certificate": "tasks/optimize_gaussian/d11_spectral_fraction_certificate.py",
    "public_reader": "tasks/wilson_loop/public_selected_config_audit.py",
    "public_smoke": "tasks/optimize_gaussian/d11_public_config_smoke.py",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _decode_index(index: int) -> tuple[int, int, int, int, int]:
    """Decode flattening order (direction,time,z,y,x)."""
    site = index % VOLUME
    time = (index // VOLUME) % TIME_EXTENT
    direction = index // (VOLUME * TIME_EXTENT)
    z, rem = divmod(site, SPATIAL_SHAPE[1] * SPATIAL_SHAPE[2])
    y, x = divmod(rem, SPATIAL_SHAPE[2])
    return direction, time, z, y, x


def _audit_configuration(label: str) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    print(json.dumps({"event": "configuration_start", "label": label}), flush=True)
    tensor, receipt = safe_load_configuration(label)
    if tuple(tensor.shape) != EXPECTED_SHAPE or tensor.dtype != np.dtype("<c16"):
        raise ValueError(f"{label}: unexpected pinned tensor shape or dtype")
    # Source order is (mu,x,y,z,t,c,c); the canonical reader order here is
    # (mu,t,z,y,x,c,c).  This is a view/axis permutation, not interpolation.
    links = tensor[:3].transpose(0, 4, 3, 2, 1, 5, 6).reshape(-1, 3, 3)
    if links.shape != (LINKS_PER_CONFIG, 3, 3):
        raise AssertionError("spatial-link inventory count changed")

    epsilons: list[float] = []
    max_by_time: list[Fraction | None] = [None] * TIME_EXTENT
    max_index_by_time: list[int | None] = [None] * TIME_EXTENT
    max_by_direction: list[Fraction | None] = [None] * 3
    max_index_by_direction: list[int | None] = [None] * 3
    top: list[tuple[Fraction, int, float]] = []
    for start in range(0, LINKS_PER_CONFIG, CHUNK_LINKS):
        stop = min(start + CHUNK_LINKS, LINKS_PER_CONFIG)
        certificate = certify_stored_link_residuals(links[start:stop])
        if certificate["link_count"] != stop - start:
            raise AssertionError("exact certificate omitted input links")
        for local_index, row in enumerate(certificate["per_link"]):
            exact_upper = Fraction(row["spectral_norm_upper_fraction"])
            rounded_upper = float(row["spectral_norm_upper_binary64"])
            if Fraction.from_float(rounded_upper) < exact_upper:
                raise ArithmeticError("per-link binary64 endpoint is not outward")
            global_index = start + local_index
            direction, time, *_ = _decode_index(global_index)
            epsilons.append(rounded_upper)
            if max_by_time[time] is None or exact_upper > max_by_time[time]:
                max_by_time[time] = exact_upper
                max_index_by_time[time] = global_index
            if max_by_direction[direction] is None or exact_upper > max_by_direction[direction]:
                max_by_direction[direction] = exact_upper
                max_index_by_direction[direction] = global_index
            top.append((exact_upper, global_index, rounded_upper))
        top.sort(key=lambda item: item[0], reverse=True)
        del top[10:]
        if stop == LINKS_PER_CONFIG or stop % (CHUNK_LINKS * 16) == 0:
            print(json.dumps({
                "event": "chunk_progress", "label": label,
                "completed_links": stop, "planned_links": LINKS_PER_CONFIG,
            }), flush=True)

    if len(epsilons) != LINKS_PER_CONFIG or any(value is None for value in max_by_time):
        raise AssertionError("exact residual denominator is incomplete")
    worst = top[0]
    epsilon = _float_outward(worst[0], upward=True)
    if Fraction.from_float(epsilon) < worst[0]:
        raise ArithmeticError("configuration epsilon endpoint is not outward")
    quantile_levels = (0.50, 0.90, 0.99, 0.999, 0.9999)
    quantile_names = ("p50", "p90", "p99", "p99.9", "p99.99")
    quantiles = np.quantile(np.asarray(epsilons), quantile_levels, method="linear")
    guard = build_d11_fraction_certificate(
        epsilon, CONTROL_POINTS, gaussian_alpha=0.1,
    )

    def location(index: int) -> dict[str, int]:
        direction, time, z, y, x = _decode_index(index)
        return {"direction": direction, "t": time, "z": z, "y": y, "x": x}

    record = {
        "label": label,
        "configuration_id": EXPECTED_CONFIGS[label]["configuration_id"],
        "topological_charge": EXPECTED_CONFIGS[label]["topological_charge"],
        "source_receipt": receipt,
        "spatial_link_denominator": {
            "planned": LINKS_PER_CONFIG, "valid": len(epsilons),
            "failed": 0, "abstained": 0,
        },
        "flattening_order": "direction,time,z,y,x",
        "exact_residual": "each binary64 component treated as an exact dyadic rational; R=U^dagger U-I; min(Frobenius, sqrt(induced 1/infinity)) upper bound",
        "sqrt_bits": 192,
        "epsilon_upper_fraction": f"{worst[0].numerator}/{worst[0].denominator}",
        "epsilon_binary64_upper": epsilon,
        "worst_link": {"location": location(worst[1]), "binary64_upper": worst[2]},
        "upper_bound_quantiles": {
            name: float(value)
            for name, value in zip(quantile_names, quantiles)
        },
        "upper_bound_counts": {
            "le_1e-8": int(np.count_nonzero(np.asarray(epsilons) <= 1e-8)),
            "le_1e-7": int(np.count_nonzero(np.asarray(epsilons) <= 1e-7)),
            "gt_1e-7": int(np.count_nonzero(np.asarray(epsilons) > 1e-7)),
        },
        "max_by_time": [
            {"t": t, "epsilon_upper_fraction": f"{value.numerator}/{value.denominator}",
             "epsilon_binary64_upper": _float_outward(value, upward=True),
             "location": location(int(max_index_by_time[t]))}
            for t, value in enumerate(max_by_time)
        ],
        "max_by_direction": [
            {"direction": d, "epsilon_upper_fraction": f"{value.numerator}/{value.denominator}",
             "epsilon_binary64_upper": _float_outward(value, upward=True),
             "location": location(int(max_index_by_direction[d]))}
            for d, value in enumerate(max_by_direction)
        ],
        "top_ten_links": [
            {"rank": rank, "epsilon_upper_fraction": f"{value.numerator}/{value.denominator}",
             "epsilon_binary64_upper": rounded, "location": location(index)}
            for rank, (value, index, rounded) in enumerate(top, start=1)
        ],
        "d11_scalar_guard": {
            "controls": CONTROL_POINTS,
            "alpha": 0.1,
            "minimum_b0_binary64_ceiling": guard["minimum_b0_binary64_ceiling"],
            "y_float_outward_interval": guard["y_float_outward_interval"],
            "h_float_outward_interval": guard["h_float_outward_interval"],
            "gaussian_step_operator_norm_binary64_upper": guard[
                "gaussian_step_operator_norm_binary64_upper"
            ],
            "sandwich_operator_norm_binary64_upper": guard[
                "sandwich_operator_norm_binary64_upper"
            ],
        },
    }
    time_rows = [
        {"label": label, **row} for row in record["max_by_time"]
    ]
    return record, time_rows


def _plot(output: Path, rows: list[dict[str, Any]], records: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.7), constrained_layout=True)
    colors = {"Q0": "#2b6f9c", "Q2": "#d4822b", "Q8": "#518b62"}
    for record in records:
        label = record["label"]
        values = [row["epsilon_binary64_upper"] for row in rows if row["label"] == label]
        axes[0].plot(np.arange(TIME_EXTENT), values, marker=".", linewidth=1.1,
                     markersize=3, color=colors[label], label=label)
    axes[0].set_yscale("log")
    axes[0].axhline(1e-7, color="#a53b4b", linestyle="--", linewidth=1,
                    label="previous caller cap (not a receipt)")
    axes[0].set(xlabel="source time slice t",
                ylabel=r"exact outward max $\|U^\dagger U-I\|_2$",
                title="Maximum across all three spatial directions/sites")
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    eps = [record["epsilon_binary64_upper"] for record in records]
    b0 = [record["d11_scalar_guard"]["minimum_b0_binary64_ceiling"]
          for record in records]
    x = np.arange(len(records))
    axes[1].plot(x - 0.08, eps, "o", markersize=7, color="#2b6f9c",
                 label="exact outward ε")
    axes[1].plot(x + 0.08, b0, "D", markersize=6, color="#b54b35",
                 label="minimum Bernstein b₀")
    axes[1].set_xticks(x, [record["label"] for record in records])
    axes[1].set_yscale("log")
    axes[1].axhline(1e-7, color="#a53b4b", linestyle="--", linewidth=1,
                    label="old analyst cap")
    axes[1].set(ylabel=r"configuration-wide outward $\epsilon$",
                title="Exact stored-link cap and D11 Bernstein floor")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Pinned public links: exact-dyadic residual → conditional D11 guard")
    fig.savefig(output / "public_link_exact_residuals.png", dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {output}")
    records: list[dict[str, Any]] = []
    time_rows: list[dict[str, Any]] = []
    for label in AUDIT_CONFIGS:
        record, rows = _audit_configuration(label)
        records.append(record)
        time_rows.extend(rows)

    output.mkdir(parents=True)
    source_snapshot = output / "source_snapshot"
    source_snapshot.mkdir()
    source_records = {}
    for name, relative in SOURCE_PATHS.items():
        path = ROOT / relative
        snapshot = source_snapshot / f"{name}.py"
        shutil.copyfile(path, snapshot)
        source_records[name] = {"path": relative, "sha256": _sha256(path),
                                "snapshot": snapshot.relative_to(output).as_posix()}

    with (output / "max_by_time.csv").open("w", encoding="utf-8", newline="") as stream:
        fields = ["label", "t", "epsilon_upper_fraction", "epsilon_binary64_upper",
                  "direction", "z", "y", "x"]
        stream.write(",".join(fields) + "\n")
        for row in time_rows:
            loc = row["location"]
            values = [row["label"], str(row["t"]), row["epsilon_upper_fraction"],
                      repr(row["epsilon_binary64_upper"]), str(loc["direction"]),
                      str(loc["z"]), str(loc["y"]), str(loc["x"])]
            stream.write(",".join(values) + "\n")

    summary = {
        "schema": "d11-public-link-exact-residual-v1",
        "status": "PUBLIC_STORED_LINK_ARITHMETIC_CERTIFIED_ONLY",
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "data_access": "three pinned topology-selected public gauge-only Nt=32 tensors; no sealed or production input",
        "configurations": {"planned": len(AUDIT_CONFIGS), "valid": len(records),
                           "failed": 0, "abstained": 0},
        "spatial_links": {"planned": len(AUDIT_CONFIGS) * LINKS_PER_CONFIG,
                          "valid": sum(r["spatial_link_denominator"]["valid"] for r in records),
                          "failed": 0, "abstained": 0,
                          "per_configuration": LINKS_PER_CONFIG},
        "source_code_hashes": source_records,
        "limitations": [
            "links are topology-selected public development fixtures, not independent Markov blocks",
            "exact residuals cover stored binary64 components and this source's enumerated spatial links only",
            "this does not establish determinant-one SU(3), source suitability, or production authorization",
            "the scalar D11 guard is conditional; operator/stencil/Clenshaw floating-point error is not certified by this link audit",
            "no trained filter, score, SLSQP comparison, D04 reference, GPU, MPI, or QUDA was evaluated",
        ],
        "records": records,
    }
    _write_json(output / "summary.json", summary)
    protocol = {
        "schema": "d11-public-link-exact-residual-protocol-v1",
        "pinned_source_commit": "032520642d25c3570300168ee6312823b8934550",
        "input_reader": "allow-listed Torch ZIP/pickle metadata reader; pickle is not executed",
        "tensor_axes": "source (mu,x,y,z,t,color,color) -> audit flattening (mu,t,z,y,x,color,color)",
        "input_hashes": {row["label"]: row["source_receipt"]["input_sha256"] for row in records},
        "calculation": "chunked exact Fraction U^dagger U-I, with 192-bit dyadic square-root outward bounds; max by t/direction/configuration",
        "guard": "existing exact-rational D11 scalar guard, using the configuration-wide outward epsilon and the existing smoke controls",
        "chunk_links": CHUNK_LINKS,
        "planned_counts": {"configs": len(AUDIT_CONFIGS), "spatial_links_per_config": LINKS_PER_CONFIG},
        "source_code_hashes": source_records,
        "not_verified": [
            "global physical representativeness, Markov ordering, or independence",
            "determinant-one condition and independent SU(3) provenance",
            "matrix-free operator and Clenshaw runtime roundoff on these real links",
            "Wilson loop measurements, valence correlators, or physical score calibration",
        ],
    }
    _write_json(output / "protocol.json", protocol)
    _plot(output, time_rows, records)

    table = [
        "|Config|links|exact outward ε|worst (mu,t,z,y,x)|min Bernstein b₀|sandwich norm upper|",
        "|---|---:|---:|---|---:|---:|",
    ]
    for row in records:
        loc = row["worst_link"]["location"]
        coord = (loc["direction"], loc["t"], loc["z"], loc["y"], loc["x"])
        guard = row["d11_scalar_guard"]
        table.append(
            f"|{row['label']}|{row['spatial_link_denominator']['valid']}|"
            f"{row['epsilon_binary64_upper']:.9e}|{coord}|"
            f"{guard['minimum_b0_binary64_ceiling']:.9e}|"
            f"{guard['sandwich_operator_norm_binary64_upper']:.12g}|"
        )
    readme = """# D11 exact residual bounds on pinned public links

**Public parser/arithmetic development evidence only.** The three input tensors are topology-selected quenched Wilson `16^3×32` gauge-only configurations. The calculation certifies stored complex128 link components; these are not independent chain blocks and are not the Optimize production source.

![Exact public-link residual diagnostics](public_link_exact_residuals.png)

""" + "\n".join(table) + """

The reader validates the pinned Q0/Q2/Q8 ZIP payload hashes and metadata without executing pickle. Source axes `(mu,x,y,z,t,color,color)` are transposed into a declared `(mu,t,z,y,x,color,color)` inventory. Every spatial link at every time slice is included; links are processed in chunks and `U†U-I` is evaluated with exact rational arithmetic on the stored binary64 components. A 192-bit dyadic square-root bracket gives an outward Frobenius and induced-norm bound; their minimum upper bound is retained. `max_by_time.csv`, per-configuration worst coordinates, exact fraction endpoints, quantiles, and the complete source/artifact hash records are included.

## Diagnostic reading

Left panel: each point is the exact outward maximum over three spatial directions and all sites at that time slice; the dashed `1e-7` line is only the earlier caller-supplied smoke cap. Right panel: the exact configuration-wide stored-link epsilon is propagated through the existing D11 scalar certificate using the same in-domain controls as the CPU smoke. This checks a scalar mathematical implication for these stored links; it does not certify the floating-point matrix-free application.

Text flow: `pinned public bytes/hash -> allow-listed reader -> exact per-link Gram residuals, full spatial/time denominator -> outward configuration epsilon -> conditional expanded-spectrum / Bernstein guard`. A failure in reader/hash, shape, non-finite value, link count, or outward endpoint aborts report generation.

## Limits and next gates

This closes only the gap between a synthetic 3×3 residual example and exact arithmetic on all stored spatial links in these three public development files. It does not establish ordered Markov sampling, representativeness, determinant-one SU(3) provenance, task-authorized source identity, a D04 E-reference, D06 bounded block-risk coverage, or either requested learned-W comparison. The D11 scalar expansion also does not include finite-precision error from constructing/applying the matrix-free stencil, Clenshaw recurrence, or outer `G²` stages on these links. No GPU/MPI/QUDA, sealed input, or physical score was used. `physical_score=null`; all physical gates remain `NOT_READY/UNCERTIFIED`.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_link_exact_residual_diagnostic`; the output path is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    artifacts = {
        path.relative_to(output).as_posix(): _sha256(path)
        for path in sorted(output.rglob("*")) if path.is_file()
    }
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "status": result["status"],
        "configurations": result["configurations"],
        "spatial_links": result["spatial_links"],
        "configuration_epsilon": {
            row["label"]: row["epsilon_binary64_upper"] for row in result["records"]
        },
        "physical_score": None,
    }, indent=2))
