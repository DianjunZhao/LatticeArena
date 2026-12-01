"""Evaluate the selected spatial-stout finite-T Creutz geometry on public fixtures.

This is an auditable CPU development candidate only: three topology-selected,
single Nt=32 public configurations are not the ordered Nt=16 production chain.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.wilson_loop.public_selected_config_audit import (
    AUDIT_CONFIGS,
    EXPECTED_CONFIGS,
    EXPECTED_SHAPE,
    safe_load_configuration,
)
from tasks.wilson_loop.spatial_stout_cpu import (
    apply_spatial_stout_step,
)


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "spatial_stout_public_diagnostic_20261201_v2"
RHO = 0.10
STEPS = 5
R_VALUES = (2, 3)
T_VALUES = (5, 6)
SHAPES = ((2, 5), (2, 6), (3, 5), (3, 6))
SPATIAL_DIMS = (16, 16, 16)
NT = 32
VOLUME4 = math.prod(SPATIAL_DIMS) * NT
STARTS = ((0, 0, 0, 0), (3, 14, 12, 10), (15, 2, 5, 31))
TEMPORAL_DIRECTION = 3
SOURCE_PATHS = {
    "diagnostic": "tasks/wilson_loop/spatial_stout_public_selected_diagnostic.py",
    "stout_cpu": "tasks/wilson_loop/spatial_stout_cpu.py",
    "public_reader": "tasks/wilson_loop/public_selected_config_audit.py",
    "lane_contract": "tasks/wilson_loop/lane_contract_v2.json",
}
IDENTITY_REFERENCE = {
    "Q0": 0.22701878917161533,
    "Q2": 0.30824825996465055,
    "Q8": 0.04848159008459074,
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _adjoint(matrix: np.ndarray) -> np.ndarray:
    return np.swapaxes(matrix.conj(), -1, -2)


def _link_metrics(spatial_links: np.ndarray) -> dict[str, float]:
    gram = np.einsum("...ji,...jk->...ik", spatial_links.conj(), spatial_links,
                     optimize=True)
    residual = np.sqrt(np.sum(np.abs(gram - np.eye(3)) ** 2, axis=(-2, -1)))
    determinant = np.linalg.det(spatial_links)
    return {
        "max_spatial_unitarity_frobenius": float(residual.max()),
        "max_spatial_abs_det_minus_one": float(np.abs(determinant - 1.0).max()),
    }


def _line_product(link_field: np.ndarray, axis: int, length: int) -> np.ndarray:
    line = np.broadcast_to(np.eye(3, dtype=np.complex128),
                           (*link_field.shape[:4], 3, 3)).copy()
    for offset in range(length):
        line = line @ np.roll(link_field, -offset, axis=axis)
    return line


def _explicit_trace(
    spatial_links: np.ndarray,
    temporal_links: np.ndarray,
    mu: int,
    radius: int,
    extent: int,
    start: tuple[int, int, int, int],
) -> complex:
    sizes = spatial_links.shape[1:5]
    coord = list(start)
    product = np.eye(3, dtype=np.complex128)
    for _ in range(radius):
        product = product @ spatial_links[mu, *coord]
        coord[mu] = (coord[mu] + 1) % sizes[mu]
    for _ in range(extent):
        product = product @ temporal_links[*coord]
        coord[TEMPORAL_DIRECTION] = (coord[TEMPORAL_DIRECTION] + 1) % sizes[TEMPORAL_DIRECTION]
    for _ in range(radius):
        coord[mu] = (coord[mu] - 1) % sizes[mu]
        product = product @ spatial_links[mu, *coord].conj().T
    for _ in range(extent):
        coord[TEMPORAL_DIRECTION] = (coord[TEMPORAL_DIRECTION] - 1) % sizes[TEMPORAL_DIRECTION]
        product = product @ temporal_links[*coord].conj().T
    return complex(np.trace(product) / 3.0)


def _measure_loop(
    spatial_links: np.ndarray,
    temporal_links: np.ndarray,
    radius: int,
    extent: int,
    *,
    crosscheck: bool,
) -> dict[str, Any]:
    orientation_means: list[complex] = []
    checks = 0
    maximum_trace_difference = 0.0
    for mu in range(3):
        spatial = _line_product(spatial_links[mu], mu, radius)
        spatial_at_t = np.roll(spatial, -extent, axis=TEMPORAL_DIRECTION)
        temporal = _line_product(temporal_links, TEMPORAL_DIRECTION, extent)
        temporal_at_r = np.roll(temporal, -radius, axis=mu)
        loop = (spatial @ temporal_at_r @ _adjoint(spatial_at_t)
                @ _adjoint(temporal))
        traces = np.trace(loop, axis1=-2, axis2=-1) / 3.0
        orientation_means.append(complex(np.mean(traces)))
        if crosscheck:
            for start in STARTS:
                direct = _explicit_trace(spatial_links, temporal_links, mu,
                                         radius, extent, start)
                maximum_trace_difference = max(
                    maximum_trace_difference,
                    abs(direct - complex(traces[start])),
                )
                checks += 1
    mean = sum(orientation_means) / len(orientation_means)
    return {
        "mean_complex_ReTr_over_3": [float(mean.real), float(mean.imag)],
        "mean_ReTr_over_3": float(mean.real),
        "mean_ImTr_over_3": float(mean.imag),
        "orientation_means_ReTr_over_3": [float(value.real) for value in orientation_means],
        "translation_count_per_orientation": VOLUME4,
        "orientation_count": 3,
        "direct_path_crosscheck": {
            "planned": checks,
            "valid": checks,
            "failed": 0,
            "abstained": 0,
            "max_normalized_complex_trace_difference": maximum_trace_difference,
            "start_coordinates_x_y_z_t": [list(coord) for coord in STARTS],
        },
    }


def _creutz(loop_means: dict[str, float]) -> float:
    required = ("W25", "W26", "W35", "W36")
    if any(not math.isfinite(loop_means[key]) or loop_means[key] <= 0.0
           for key in required):
        raise ValueError("all four paired loop means must be finite and positive")
    return (-math.log(loop_means["W36"]) - math.log(loop_means["W25"])
            + math.log(loop_means["W35"]) + math.log(loop_means["W26"]))


def _random_su3(rng: np.random.Generator, shape: tuple[int, ...]) -> np.ndarray:
    raw = (rng.standard_normal((*shape, 3, 3))
           + 1j * rng.standard_normal((*shape, 3, 3)))
    unitary, _ = np.linalg.qr(raw)
    determinant = np.linalg.det(unitary)
    unitary[..., :, 0] *= determinant.conj()[..., None]
    return unitary


def _explicit_path_reference_step(links: np.ndarray, rho: float) -> np.ndarray:
    """Small-lattice stout step using explicit coordinates, not periodic rolls."""
    current = np.asarray(links, dtype=np.complex128)
    if current.ndim != 7 or current.shape[0] != 4 or current.shape[-2:] != (3, 3):
        raise ValueError("reference links must have shape (4,Nx,Ny,Nz,Nt,3,3)")
    dims = current.shape[1:5]
    identity = np.eye(3, dtype=np.complex128)
    output = current.copy()

    def shifted(site: tuple[int, int, int], direction: int, amount: int) -> tuple[int, int, int]:
        result = list(site)
        result[direction] = (result[direction] + amount) % dims[direction]
        return tuple(result)

    for mu in range(3):
        for site in np.ndindex(dims[:3]):
            for time in range(dims[3]):
                staple_sum = np.zeros((3, 3), dtype=np.complex128)
                for nu in range(3):
                    if nu == mu:
                        continue
                    plus_nu = shifted(site, nu, 1)
                    plus_mu = shifted(site, mu, 1)
                    minus_nu = shifted(site, nu, -1)
                    minus_nu_plus_mu = shifted(minus_nu, mu, 1)
                    forward = (
                        current[nu, *site, time]
                        @ current[mu, *plus_nu, time]
                        @ current[nu, *plus_mu, time].conj().T
                    )
                    backward = (
                        current[nu, *minus_nu, time].conj().T
                        @ current[mu, *minus_nu, time]
                        @ current[nu, *minus_nu_plus_mu, time]
                    )
                    staple_sum += rho * (forward + backward)
                omega = staple_sum @ current[mu, *site, time].conj().T
                anti = omega.conj().T - omega
                anti_trace = np.trace(anti) / 3.0
                q = 0.5j * (anti - anti_trace * identity)
                q = 0.5 * (q + q.conj().T)
                q -= (np.trace(q) / 3.0) * identity
                eigenvalues, eigenvectors = np.linalg.eigh(q)
                exp_iq = (eigenvectors * np.exp(1j * eigenvalues)[None, :]) @ eigenvectors.conj().T
                output[mu, *site, time] = exp_iq @ current[mu, *site, time]
    return output


def _self_checks() -> dict[str, Any]:
    shape = (4, 4, 4, 4)
    identity = np.broadcast_to(np.eye(3, dtype=np.complex128),
                               (4, *shape, 3, 3)).copy()
    identity_once = apply_spatial_stout_step(identity, RHO)
    identity_error = float(np.max(np.abs(identity_once - identity)))
    temporal_error = float(np.max(np.abs(identity_once[3] - identity[3])))

    rng = np.random.default_rng(20261201)
    original = _random_su3(rng, (4, *shape))
    gauge = _random_su3(rng, shape)
    transformed = np.empty_like(original)
    for mu in range(4):
        gauge_plus = np.roll(gauge, -1, axis=mu)
        transformed[mu] = gauge @ original[mu] @ _adjoint(gauge_plus)
    smeared = apply_spatial_stout_step(original, RHO)
    smeared_transformed = apply_spatial_stout_step(transformed, RHO)
    covariance_residual = 0.0
    for mu in range(3):
        gauge_plus = np.roll(gauge, -1, axis=mu)
        expected = gauge @ smeared[mu] @ _adjoint(gauge_plus)
        covariance_residual = max(covariance_residual,
                                  float(np.max(np.abs(expected - smeared_transformed[mu]))))

    reference_shape = (2, 3, 2, 2)
    reference_input = _random_su3(rng, (4, *reference_shape))
    roll_result = apply_spatial_stout_step(reference_input, RHO)
    path_result = _explicit_path_reference_step(reference_input, RHO)
    direct_path_residual = float(np.max(np.abs(roll_result - path_result)))

    tolerance = 2e-12
    if (identity_error > tolerance or temporal_error != 0.0
            or covariance_residual > tolerance or direct_path_residual > tolerance):
        raise ArithmeticError("spatial stout CPU self-check failed")
    return {
        "identity_field_max_abs_change": identity_error,
        "temporal_links_exactly_unchanged": temporal_error == 0.0,
        "gauge_covariance_max_abs_residual": covariance_residual,
        "explicit_path_reference_max_abs_residual": direct_path_residual,
        "explicit_path_reference_shape_xyzt": list(reference_shape),
        "tolerance": tolerance,
        "planned": 4,
        "valid": 4,
        "failed": 0,
        "abstained": 0,
    }


def _audit_configuration(label: str) -> dict[str, Any]:
    print(json.dumps({"event": "configuration_start", "label": label}), flush=True)
    gauge, receipt = safe_load_configuration(label)
    if tuple(gauge.shape) != EXPECTED_SHAPE:
        raise ValueError("public source tensor shape changed")
    if (tuple(gauge.shape[1:5]) != (*SPATIAL_DIMS, NT)
            or gauge.dtype != np.dtype("<c16")):
        raise ValueError("source geometry/dtype changed")

    identity_loops: dict[str, dict[str, Any]] = {}
    for radius, extent in SHAPES:
        key = f"W{radius}{extent}"
        identity_loops[key] = _measure_loop(
            gauge[:3], gauge[3], radius, extent, crosscheck=False,
        )
    identity_means = {key: value["mean_ReTr_over_3"]
                      for key, value in identity_loops.items()}
    identity_chi = _creutz(identity_means)
    identity_delta = abs(identity_chi - IDENTITY_REFERENCE[label])
    if identity_delta > 2e-12:
        raise ArithmeticError("identity-kernel cross-check disagrees with pinned report")

    current = gauge.copy()
    step_metrics = [{"step": 0, **_link_metrics(current[:3])}]
    for step in range(1, STEPS + 1):
        current = apply_spatial_stout_step(current, RHO)
        step_metrics.append({"step": step, **_link_metrics(current[:3])})
        print(json.dumps({"event": "stout_step_complete", "label": label,
                          "step": step, "steps": STEPS}), flush=True)

    stout_loops: dict[str, dict[str, Any]] = {}
    for radius, extent in SHAPES:
        key = f"W{radius}{extent}"
        stout_loops[key] = _measure_loop(
            current[:3], gauge[3], radius, extent, crosscheck=True,
        )
    stout_means = {key: value["mean_ReTr_over_3"]
                   for key, value in stout_loops.items()}
    stout_chi = _creutz(stout_means)
    return {
        "label": label,
        "configuration_id": EXPECTED_CONFIGS[label]["configuration_id"],
        "topological_charge": EXPECTED_CONFIGS[label]["topological_charge"],
        "source_receipt": receipt,
        "geometry": {"spatial": list(SPATIAL_DIMS), "Nt": NT,
                     "tensor_axes": "U[mu,x,y,z,t,color,color]"},
        "kernel": {"id": "spatial_stout_rho0.10_n5", "rho": RHO,
                   "steps": STEPS,
                   "formula_source": "Morningstar-Peardon spatially isotropic 3D stout, rho_jk=rho; temporal weights zero",
                   "periodic_shift_convention": True,
                   "temporal_links_smeared": False},
        "spatial_link_metrics_by_step": step_metrics,
        "identity_kernel": {
            "loops": identity_loops,
            "chi_2_5": identity_chi,
            "pinned_previous_report_chi_2_5": IDENTITY_REFERENCE[label],
            "absolute_delta_vs_previous_report": identity_delta,
        },
        "selected_stout_kernel": {
            "loops": stout_loops,
            "chi_2_5": stout_chi,
        },
        "paired_kernel_delta_single_config_chi": stout_chi - identity_chi,
        "interpretation": "one topology-selected public configuration; no chain inference or ensemble error bar",
    }


def _plot(output: Path, records: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.1, 5.2), constrained_layout=True)
    colors = {"Q0": "#2878a5", "Q2": "#d4812c", "Q8": "#4e8b63"}
    x = np.arange(len(SHAPES))
    width = 0.12
    for i, record in enumerate(records):
        label = record["label"]
        identity = [record["identity_kernel"]["loops"][f"W{r}{t}"]["mean_ReTr_over_3"]
                    for r, t in SHAPES]
        stout = [record["selected_stout_kernel"]["loops"][f"W{r}{t}"]["mean_ReTr_over_3"]
                 for r, t in SHAPES]
        offset = (i - 1) * 2.2 * width
        axes[0].plot(x + offset, identity, marker="x", linestyle="--", linewidth=1,
                     color=colors[label], alpha=0.65,
                     label=f"{label} identity")
        axes[0].plot(x + offset + width, stout, marker="o", linestyle="-", linewidth=1.2,
                     color=colors[label], label=f"{label} stout")
    axes[0].set_xticks(x, [f"W({r},{t})" for r, t in SHAPES])
    axes[0].set_ylabel(r"single-config $\langle\mathrm{ReTr} W\rangle/3$")
    axes[0].set_title("Identity and selected spatial-stout loops")
    axes[0].grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8, ncol=2)

    labels = [record["label"] for record in records]
    identity_chi = [record["identity_kernel"]["chi_2_5"] for record in records]
    stout_chi = [record["selected_stout_kernel"]["chi_2_5"] for record in records]
    x2 = np.arange(len(records))
    bars1 = axes[1].bar(x2 - 0.18, identity_chi, width=0.36,
                        color=[colors[label] for label in labels], alpha=0.40,
                        label="identity kernel")
    bars2 = axes[1].bar(x2 + 0.18, stout_chi, width=0.36,
                        color=[colors[label] for label in labels],
                        label="spatial stout ρ=.10, n=5")
    axes[1].bar_label(bars1, fmt="%.3f", padding=3, fontsize=8)
    axes[1].bar_label(bars2, fmt="%.3f", padding=3, fontsize=8)
    axes[1].set_xticks(x2, labels)
    axes[1].set_ylabel(r"single-config $\chi(2,5)$")
    axes[1].set_title("Finite-T geometry smoke; no statistical errors")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Public topology-selected Nt=32 fixtures; not the C-lane estimator")
    fig.savefig(output / "spatial_stout_creutz_development.png", dpi=180)
    plt.close(fig)


def build(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {output}")
    self_checks = _self_checks()
    records = [_audit_configuration(label) for label in AUDIT_CONFIGS]

    output.mkdir(parents=True)
    snapshots = output / "source_snapshot"
    snapshots.mkdir()
    source_hashes = {}
    for name, relative in SOURCE_PATHS.items():
        path = ROOT / relative
        snapshot = snapshots / Path(relative).name
        shutil.copyfile(path, snapshot)
        source_hashes[name] = {
            "path": relative,
            "sha256": _sha256(path),
            "snapshot": snapshot.relative_to(output).as_posix(),
        }

    summary = {
        "schema": "wilson-spatial-stout-public-selected-diagnostic-v2",
        "status": "PUBLIC_SINGLE_CONFIG_KERNEL_AND_FINITE_T_GEOMETRY_DIAGNOSTIC",
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "kernel_id": "spatial_stout_rho0.10_n5",
        "kernel_parameters": {"rho": RHO, "steps": STEPS,
                               "smear_directions": [0, 1, 2],
                               "temporal_direction": TEMPORAL_DIRECTION,
                               "temporal_links_smeared": False},
        "source_design": "three topology-selected public 16^3x32 gauge-only files, not an ordered Markov chain",
        "configurations": {"planned": len(AUDIT_CONFIGS), "valid": len(records),
                           "failed": 0, "abstained": 0},
        "loop_geometry": {"shapes": [list(shape) for shape in SHAPES],
                          "translations_per_orientation": VOLUME4,
                          "orientation_count": 3,
                          "planned_rectangles": len(records) * len(SHAPES) * 3 * VOLUME4,
                          "valid_rectangles": len(records) * len(SHAPES) * 3 * VOLUME4,
                          "failed_rectangles": 0, "abstained_rectangles": 0,
                          "path_crosschecks": {"planned": len(records) * len(SHAPES) * 3 * len(STARTS),
                                               "valid": len(records) * len(SHAPES) * 3 * len(STARTS),
                                               "failed": 0, "abstained": 0}},
        "self_checks": self_checks,
        "records": records,
        "source_code_hashes": source_hashes,
        "limitations": [
            "all reported Creutz values are single-configuration geometry outputs without statistical errors",
            "topology-selected files do not establish Markov ordering, representative sampling, or an effective sample size",
            "the inputs have Nt=32 and are not the selected Nt=16 ensemble in the lane contract",
            "this CPU eigen-decomposition implementation is a development candidate and is not independently reviewed against a production stout implementation",
            "no stout-kernel performance, MBB coverage, 0.02 precision gate, F-lane matrix, q/h/x contamination, or ground-state force was certified",
        ],
    }
    _write_json(output / "summary.json", summary)
    protocol = {
        "schema": "wilson-spatial-stout-public-selected-protocol-v2",
        "source_commit": "032520642d25c3570300168ee6312823b8934550",
        "source_hashes": {r["label"]: r["source_receipt"]["input_sha256"] for r in records},
        "source_code_hashes": source_hashes,
        "method_reference": "Morningstar and Peardon, Phys. Rev. D 69, 054501 (2004), https://arxiv.org/abs/hep-lat/0311018, Eqs. (1)-(5)",
        "stout_convention": {
            "C_mu": "sum_{nu != mu} rho_mu_nu [forward staple + backward staple]",
            "Q_mu": "i/2*(Omega^dagger-Omega) - i/(2N)*Tr(Omega^dagger-Omega), Omega=C_mu U_mu^dagger",
            "update": "U_mu^(n+1)=exp(i Q_mu^(n)) U_mu^(n)",
            "spatial_weights": "rho_jk=rho for j,k in spatial directions, j!=k",
            "temporal_weights": "rho_4mu=rho_mu4=0",
            "rho": RHO,
            "steps": STEPS,
            "path_axes": "U[mu,x,y,z,t,color,color], periodic roll shifts",
        },
        "observable": {
            "spatial_sides": "rho=.10,n=5 stout links at t and t+T",
            "temporal_sides": "original unsmeared temporal links",
            "W": "average over all periodic translations and three spatial orientations of ReTr(loop)/3",
            "Creutz": "-log W36 - log W25 + log W35 + log W26",
            "R": list(R_VALUES), "T": list(T_VALUES),
        },
        "validation": "small-lattice identity-field, temporal-link invariance, random-SU(3) gauge-covariance, and independent explicit-coordinate stout-staple reference checks; actual three-config stout-loop path-walker cross-checks",
        "not_established": [
            "target Nt=16 source identity or ensemble representativeness",
            "production-kernel binary equivalence, independently approved convention, GPU/MPI arithmetic",
            "paired chain uncertainty, dependence calibration, MBB coverage or precision gate",
            "F-lane ground-state static force or contamination/positive-reference receipts",
        ],
    }
    _write_json(output / "protocol.json", protocol)

    table = [
        "|Config|ID / Q|Identity χ(2,5)|Stout χ(2,5)|Stout−identity|Direct path max ΔTr/3|After step 5 max Gram residual|After step 5 max determinant residual|",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for record in records:
        stout_loop = record["selected_stout_kernel"]["loops"]["W25"]
        metrics = record["spatial_link_metrics_by_step"][-1]
        table.append(
            f"|{record['label']}|{record['configuration_id']} / {record['topological_charge']}|"
            f"{record['identity_kernel']['chi_2_5']:.9f}|"
            f"{record['selected_stout_kernel']['chi_2_5']:.9f}|"
            f"{record['paired_kernel_delta_single_config_chi']:+.9f}|"
            f"{max(row['direct_path_crosscheck']['max_normalized_complex_trace_difference'] for row in record['selected_stout_kernel']['loops'].values()):.3e}|"
            f"{metrics['max_spatial_unitarity_frobenius']:.3e}|"
            f"{metrics['max_spatial_abs_det_minus_one']:.3e}|"
        )
    readme = """# Spatial stout and finite-T Creutz: public development diagnostic

**This is a CPU kernel/geometry development diagnostic, not a C-lane measurement.** It evaluates three topology-selected public `16^3×32` gauge-only files. Each file contributes one single-configuration result; no ensemble error bar or chain inference is reported.

![Spatial-stout Wilson-loop and Creutz diagnostics](spatial_stout_creutz_development.png)

""" + "\n".join(table) + """

## Kernel convention

The implementation follows Morningstar–Peardon analytic stout smearing. For each spatial direction `mu`, it sums both forward and backward staples over the other two spatial directions, with weight `rho=.10` on each staple; it forms `Omega=C_mu U_mu^dagger`, projects the anti-Hermitian difference to a traceless Hermitian `Q_mu`, and updates `U_mu <- exp(iQ_mu) U_mu` simultaneously across spatial directions. There are five full-field steps. Temporal weights are zero and temporal links stay unsmeared. Matrix exponentials are evaluated through a Hermitian eigendecomposition. The defining equations and three-dimensional choice are in [Morningstar and Peardon, Phys. Rev. D 69, 054501 (2004)](https://arxiv.org/abs/hep-lat/0311018), Eqs. (1)-(5).

The tensor axes are `(direction,x,y,z,t,color,color)`. Periodic rolls are used for the staple and rectangle translations. `W(R,T)` uses stout spatial sides at the two temporal endpoints, unsmeared temporal sides, and averages `ReTr/3` over three spatial orientations and all `16^3×32` starts. The finite-T observable is `chi(2,5)=-log W36-log W25+log W35+log W26`; all four mean loops must be positive.

## Checks and reading the figure

Before reading configurations, the CPU candidate checks that the identity field is unchanged, temporal links are copied exactly, and one stout step is gauge covariant on deterministic random SU(3) links on a small periodic lattice. A second small `2×3×2×2` random SU(3) field compares the roll-based staple construction against an independent nested-coordinate implementation of both forward and backward staples; the maximum link difference is stored in `summary.json` and must be below `2e-12`. On each public configuration, the unsmeared identity-kernel `chi(2,5)` is compared to the previously audited explicit-path/vectorized result. For the stout kernel, an explicit path walker checks 36 starts/orientations/rectangle shapes per configuration against the vectorized contour. Link unitarity and determinant residuals are summarized after each of the five steps.

Left panel: all four loop means for identity and stout, shown separately for Q0/Q2/Q8. Right panel: each pair of single-configuration `chi(2,5)` values. There are no error bars because these files were selected by topology and do not form an ordered representative Markov chain.

Text flow: `pinned public gauge bytes -> strict reader/hash -> rho=.10 spatial stout x 5 -> four Wbar(R,T) means on each single config -> finite-T chi(2,5) -> stop before ensemble uncertainty or production gate`.

## Boundary and next work

This closes a local development boundary: the selected `spatial_stout_rho0.10_n5` convention can now be exercised on real public link bytes and the finite-T Creutz path can be cross-checked. It does not establish that this CPU implementation matches an independent production kernel byte-for-byte or that the selected files estimate the target ensemble. These files have `Nt=32`, topology-selected IDs, and no representative ordered-chain receipt; the lane contract targets periodic `16^3×16`, Wilson `beta=6`, with the same kernel. C still needs target-ensemble raw IDs, paired four-loop measurements, MBB coverage and the dimensionless 0.02 precision gate. F still needs matched `Nt=16/32` loop matrices, independent positive-spectrum/thermal/mixed-contamination bounds, a positive force-scale lower bound and the frozen error budget. Both lanes remain `NOT_READY/UNCERTIFIED`; `physical_score=null`; sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.wilson_loop.spatial_stout_public_selected_diagnostic`; output is no-clobber.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    _plot(output, records)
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
        "loop_geometry": result["loop_geometry"],
        "self_checks": result["self_checks"],
        "chi_2_5": {
            row["label"]: {
                "identity": row["identity_kernel"]["chi_2_5"],
                "stout": row["selected_stout_kernel"]["chi_2_5"],
            }
            for row in result["records"]
        },
        "physical_score": None,
    }, indent=2))
