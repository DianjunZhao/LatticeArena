"""Safely audit topology-selected public LATTICE2025 16c32 gauge-link tensors.

This reads a narrowly allow-listed Torch ZIP tensor without executing pickle.
It is a one-configuration format/link diagnostic, not a Wilson-lane estimator.
"""
from __future__ import annotations

import hashlib
import json
import math
import pickletools
import shutil
from pathlib import Path
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_INPUT = ROOT / "data/wilson/lattice2025_16c32/Q0.pt"
DEFAULT_OUTPUT = Path(__file__).with_name("public_selected_config_audit_20261201_v1")
EXPECTED_CONFIGS = {
    "Q0": {"configuration_id": 282, "topological_charge": 0,
           "sha256": "de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9",
           "git_blob": "dc5778fa09672311ec52d11af0b6e66b3b36c29f"},
    "Q2": {"configuration_id": 472, "topological_charge": 2,
           "sha256": "c3bc0ae666947032129bdb4a0904aab263584b3ba5b6a4731f5dbb219f6fc0bd",
           "git_blob": "cdde7db641c7521388a9ededae6bed20aebc0aec"},
    "Q8": {"configuration_id": 591, "topological_charge": 8,
           "sha256": "021f309df6fb14ed9a32bba95ad92a18c697a371aa883542ca9b6c7c8c992470",
           "git_blob": "382b46c0bd024837f5b60437a24af7098ddcfc22"},
}
AUDIT_CONFIGS = ("Q0", "Q2", "Q8")
SOURCE_COMMIT = "032520642d25c3570300168ee6312823b8934550"
QCD_ML_COMMIT = "ddad1f7880e2c3eb8a88a46382eb9db1aaf58c62"
EXPECTED_SHAPE = (4, 16, 16, 16, 32, 3, 3)
EXPECTED_STRIDES = (1179648, 73728, 4608, 288, 9, 3, 1)
MEMBER_SUFFIXES = (
    "data.pkl", "byteorder", "data/0", "version", ".data/serialization_id",
)
EXPECTED_PICKLE_OPS = (
    "PROTO", "GLOBAL", "BINPUT", "MARK", "MARK", "BINUNICODE", "BINPUT",
    "GLOBAL", "BINPUT", "BINUNICODE", "BINPUT", "BINUNICODE", "BINPUT",
    "BININT", "TUPLE", "BINPUT", "BINPERSID", "BININT1", "MARK",
    "BININT1", "BININT1", "BININT1", "BININT1", "BININT1", "BININT1",
    "BININT1", "TUPLE", "BINPUT", "MARK", "BININT", "BININT", "BININT2",
    "BININT2", "BININT1", "BININT1", "BININT1", "TUPLE", "BINPUT",
    "NEWFALSE", "GLOBAL", "BINPUT", "EMPTY_TUPLE", "REDUCE", "BINPUT",
    "TUPLE", "BINPUT", "REDUCE", "BINPUT", "STOP",
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git_blob_sha1(data: bytes) -> str:
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def _integer_ops(ops: list[tuple[object, object, int]], lo: int, hi: int) -> tuple[int, ...]:
    integer_names = {"BININT", "BININT1", "BININT2"}
    return tuple(int(arg) for op, arg, pos in ops
                 if lo < pos < hi and op.name in integer_names)


def safe_load_configuration(label: str, path: Path | None = None) -> tuple[np.ndarray, dict[str, object]]:
    """Load the pinned complex128 tensor after strict ZIP/pickle-metadata checks."""
    if label not in EXPECTED_CONFIGS:
        raise ValueError(f"configuration label not allow-listed: {label!r}")
    if path is None:
        path = DEFAULT_INPUT.with_name(f"{label}.pt")
    expected = EXPECTED_CONFIGS[label]
    raw_file = path.read_bytes()
    file_sha = hashlib.sha256(raw_file).hexdigest()
    blob_sha = git_blob_sha1(raw_file)
    if file_sha != expected["sha256"] or blob_sha != expected["git_blob"]:
        raise ValueError(f"{label} bytes do not match the pinned public source file")

    with ZipFile(path) as archive:
        names = tuple(archive.namelist())
        expected_members = tuple(f"{label}/{suffix}" for suffix in MEMBER_SUFFIXES)
        if names != expected_members:
            raise ValueError(f"unexpected Torch ZIP member list: {names!r}")
        bad_member = archive.testzip()
        if bad_member is not None:
            raise ValueError(f"ZIP CRC check failed for {bad_member}")
        pickle_bytes = archive.read(f"{label}/data.pkl")
        ops = list(pickletools.genops(pickle_bytes))
        names_seen = tuple(op.name for op, _, _ in ops)
        if names_seen != EXPECTED_PICKLE_OPS:
            raise ValueError("pickle metadata opcode sequence changed; refusing to interpret")
        globals_seen = tuple(arg for op, arg, _ in ops if op.name == "GLOBAL")
        if globals_seen != (
            "torch._utils _rebuild_tensor_v2", "torch ComplexDoubleStorage",
            "collections OrderedDict",
        ):
            raise ValueError("unexpected pickle globals; no pickle execution was attempted")
        storage_size = next(int(arg) for op, arg, _ in ops
                            if op.name == "BININT" and int(arg) == 4718592)
        shape = _integer_ops(ops, 112, 130)
        strides = _integer_ops(ops, 130, 154)
        if shape != EXPECTED_SHAPE or strides != EXPECTED_STRIDES:
            raise ValueError(f"unexpected tensor shape/strides: {shape!r}/{strides!r}")
        if storage_size * 16 != archive.getinfo(f"{label}/data/0").file_size:
            raise ValueError("storage element count does not match payload size")
        byteorder = archive.read(f"{label}/byteorder")
        if byteorder != b"little":
            raise ValueError(f"unsupported tensor byte order: {byteorder!r}")
        payload = archive.read(f"{label}/data/0")
        if len(payload) != math.prod(EXPECTED_SHAPE) * 16:
            raise ValueError("tensor payload length does not match the pinned shape")

    tensor = np.frombuffer(payload, dtype="<c16").reshape(EXPECTED_SHAPE)
    receipt = {
        "label": label,
        "configuration_id": expected["configuration_id"],
        "topological_charge": expected["topological_charge"],
        "input_path": (path.resolve().relative_to(ROOT).as_posix()
                       if path.resolve().is_relative_to(ROOT)
                       else path.name),
        "input_bytes": len(raw_file),
        "input_sha256": file_sha,
        "github_git_blob_sha1": blob_sha,
        "tensor_payload_sha256": hashlib.sha256(payload).hexdigest(),
        "tensor_shape": list(EXPECTED_SHAPE),
        "tensor_strides": list(EXPECTED_STRIDES),
        "dtype": "little-endian complex128",
        "torch_pickle_executed": False,
        "zip_crc_check": "passed",
    }
    return tensor, receipt


def safe_load_q0(path: Path = DEFAULT_INPUT) -> tuple[np.ndarray, dict[str, object]]:
    """Compatibility wrapper used by the D11 public-link smoke."""
    return safe_load_configuration("Q0", path)


def _link_diagnostics(u: np.ndarray) -> tuple[dict[str, object], np.ndarray]:
    gram = np.einsum("...ji,...jk->...ik", u.conj(), u, optimize=True)
    delta = gram - np.eye(3, dtype=np.complex128)
    fro = np.sqrt(np.sum(np.abs(delta) ** 2, axis=(-2, -1)))
    max_entry = np.max(np.abs(delta), axis=(-2, -1))
    det = np.linalg.det(u)
    det_error = np.abs(det - 1.0)
    worst_fro_index = tuple(int(i) for i in np.unravel_index(int(np.argmax(fro)), fro.shape))
    worst_det_index = tuple(int(i) for i in np.unravel_index(int(np.argmax(det_error)), det_error.shape))
    return {
        "link_count": int(np.prod(u.shape[:5])),
        "finite_all": bool(np.isfinite(u).all()),
        "unitarity_frobenius": {
            "max": float(fro.max()), "p50": float(np.quantile(fro, .5)),
            "p99": float(np.quantile(fro, .99)),
            "p9999": float(np.quantile(fro, .9999)),
        },
        "unitarity_max_entry": {
            "max": float(max_entry.max()), "p50": float(np.quantile(max_entry, .5)),
            "p99": float(np.quantile(max_entry, .99)),
            "p9999": float(np.quantile(max_entry, .9999)),
        },
        "determinant_abs_error": {
            "max": float(det_error.max()), "p50": float(np.quantile(det_error, .5)),
            "p99": float(np.quantile(det_error, .99)),
            "p9999": float(np.quantile(det_error, .9999)),
        },
        "determinant_abs_min": float(np.abs(det).min()),
        "determinant_abs_max": float(np.abs(det).max()),
        "determinant_phase_abs_max": float(np.abs(np.angle(det)).max()),
        "unitarity_frobenius_by_direction": [
            float(fro[mu].max()) for mu in range(4)
        ],
        "unitarity_frobenius_worst_index_mu_x_y_z_t": list(worst_fro_index),
        "determinant_abs_error_worst_index_mu_x_y_z_t": list(worst_det_index),
    }, fro


def _periodic_plaquettes(u: np.ndarray) -> dict[str, float]:
    # Source axes are (direction,x,y,z,t,color,color); qcd_ml uses periodic roll.
    values: dict[str, float] = {}
    for mu in range(4):
        for nu in range(mu + 1, 4):
            um = u[mu]
            un = u[nu]
            un_xm = np.roll(un, -1, axis=mu)
            um_xn = np.roll(um, -1, axis=nu)
            loop = (um @ un_xm
                    @ np.swapaxes(um_xn.conj(), -1, -2)
                    @ np.swapaxes(un.conj(), -1, -2))
            trace = np.trace(loop, axis1=-2, axis2=-1).real / 3.0
            values[f"{mu}{nu}"] = float(trace.mean())
    return values


def _line_product(link_field: np.ndarray, axis: int, length: int) -> np.ndarray:
    line = np.broadcast_to(np.eye(3, dtype=np.complex128), (*link_field.shape[:4], 3, 3)).copy()
    for offset in range(length):
        line = line @ np.roll(link_field, -offset, axis=axis)
    return line


def _identity_creutz(u: np.ndarray) -> dict[str, object]:
    """Single-configuration identity-kernel Wilson rectangles and chi(2,5)."""
    temporal_axis = 3
    means: dict[str, float] = {}
    sample_coords = ((0, 0, 0, 0), (3, 14, 12, 10), (15, 2, 5, 31))
    direct_checks = 0
    direct_max_trace_delta = 0.0
    for radius in (2, 3):
        for extent in (5, 6):
            orientation_values = []
            for mu in range(3):
                spatial = _line_product(u[mu], mu, radius)
                spatial_at_t = np.roll(spatial, -extent, axis=temporal_axis)
                temporal = _line_product(u[temporal_axis], temporal_axis, extent)
                temporal_at_r = np.roll(temporal, -radius, axis=mu)
                loop = (spatial @ temporal_at_r
                        @ np.swapaxes(spatial_at_t.conj(), -1, -2)
                        @ np.swapaxes(temporal.conj(), -1, -2))
                for start in sample_coords:
                    coord = list(start)
                    matrix = np.eye(3, dtype=np.complex128)
                    for _ in range(radius):
                        matrix = matrix @ u[mu, *coord]
                        coord[mu] = (coord[mu] + 1) % u.shape[mu + 1]
                    for _ in range(extent):
                        matrix = matrix @ u[temporal_axis, *coord]
                        coord[temporal_axis] = (coord[temporal_axis] + 1) % u.shape[4]
                    for _ in range(radius):
                        coord[mu] = (coord[mu] - 1) % u.shape[mu + 1]
                        matrix = matrix @ u[mu, *coord].conj().T
                    for _ in range(extent):
                        coord[temporal_axis] = (coord[temporal_axis] - 1) % u.shape[4]
                        matrix = matrix @ u[temporal_axis, *coord].conj().T
                    direct_max_trace_delta = max(
                        direct_max_trace_delta,
                        float(abs(np.trace(matrix - loop[start]) / 3.0)),
                    )
                    direct_checks += 1
                orientation_values.append(
                    np.trace(loop, axis1=-2, axis2=-1).real / 3.0
                )
            means[f"W{radius}{extent}"] = float(np.mean(orientation_values))
    positive = all(value > 0.0 for value in means.values())
    chi = None
    if positive:
        chi = -(
            np.log(means["W36"]) + np.log(means["W25"])
            - np.log(means["W35"]) - np.log(means["W26"])
        )
        chi = float(chi)
    return {
        "kernel": "identity/no smearing",
        "temporal_direction_index": 3,
        "spatial_orientation_average": [0, 1, 2],
        "translation_average": "all periodic sites in the single configuration",
        "loop_means_ReTr_over_3": means,
        "direct_path_crosscheck": {
            "planned": 4 * 3 * len(sample_coords),
            "valid": direct_checks,
            "max_normalized_complex_trace_difference": direct_max_trace_delta,
            "sample_start_coordinates_x_y_z_t": [list(coord) for coord in sample_coords],
        },
        "all_loop_means_positive": positive,
        "chi_2_5_single_config": chi,
        "formula": "-[log W36 + log W25 - log W35 - log W26]",
        "estimand_status": "single-configuration identity-kernel development observable; not the frozen stout ensemble estimand",
    }


def _plot(out: Path, fro_by_config: dict[str, np.ndarray],
          plaquettes_by_config: dict[str, dict[str, float]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
    largest = max(float(values.max()) for values in fro_by_config.values())
    bins = np.logspace(-14, math.log10(max(largest * 1.05, 1e-13)), 60)
    palette = {"Q0": "#356a9a", "Q2": "#f28e2b", "Q8": "#65a765"}
    for label, values in fro_by_config.items():
        axes[0].hist(values.ravel(), bins=bins, density=False, histtype="step",
                     linewidth=1.6, color=palette[label], label=label)
    axes[0].set_xscale("log")
    axes[0].set(xlabel=r"$\|U^\dagger U-I\|_F$ per link", ylabel="link count",
                title="Per-config spatial + temporal link residuals")
    axes[0].legend(fontsize=8)

    plane_labels = list(next(iter(plaquettes_by_config.values())))
    x = np.arange(len(plane_labels))
    width = .24
    for i, (label, values) in enumerate(plaquettes_by_config.items()):
        offset = (i - (len(plaquettes_by_config) - 1) / 2) * width
        axes[1].bar(x + offset, [values[key] for key in plane_labels], width,
                    color=palette[label], label=label)
    axes[1].set_xticks(x, plane_labels)
    axes[1].set(xlabel=r"direction plane $\mu\nu$", ylabel=r"mean ReTr(P)/3",
                title="Periodic plaquette by plane and Q label")
    axes[1].legend(fontsize=8)
    fig.suptitle("Three topology-selected Nt=32 configs; development diagnostics only")
    fig.savefig(out / "link_diagnostics.png", dpi=180)
    plt.close(fig)


def _plot_identity_creutz(out: Path, diagnostics: dict[str, dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2), constrained_layout=True)
    keys = ["W25", "W26", "W35", "W36"]
    palette = {"Q0": "#356a9a", "Q2": "#f28e2b", "Q8": "#65a765"}
    x = np.arange(len(keys))
    width = .24
    for i, (label, diagnostic) in enumerate(diagnostics.items()):
        means = diagnostic["loop_means_ReTr_over_3"]
        offset = (i - (len(diagnostics) - 1) / 2) * width
        axes[0].bar(x + offset, [means[key] for key in keys], width,
                    color=palette[label], label=label)
    axes[0].set_xticks(x, keys)
    axes[0].legend(fontsize=8)
    axes[0].set(ylabel=r"single-config mean $ReTr(W)/3$",
                title="Identity-kernel loop inputs")
    chi_vals = [diagnostic["chi_2_5_single_config"] for diagnostic in diagnostics.values()]
    labels = list(diagnostics)
    bars = axes[1].bar(labels, chi_vals,
                       color=[palette[label] for label in labels])
    axes[1].bar_label(bars, fmt="%.4f", padding=3, fontsize=8)
    axes[1].set(ylabel="single-configuration Creutz value",
                title="Identity-kernel algebraic combination")
    fig.suptitle("Unsmeared periodic Wilson-loop development smoke; topology-selected configs")
    fig.savefig(out / "identity_creutz_smoke.png", dpi=180)
    plt.close(fig)


def build(input_path: Path = DEFAULT_INPUT, output: Path = DEFAULT_OUTPUT) -> dict[str, object]:
    output.mkdir(parents=True, exist_ok=False)
    records: dict[str, dict[str, object]] = {}
    residuals: dict[str, np.ndarray] = {}
    plaquettes_by_config: dict[str, dict[str, float]] = {}
    creutz_by_config: dict[str, dict[str, object]] = {}
    for label in AUDIT_CONFIGS:
        path = input_path if label == "Q0" else input_path.with_name(f"{label}.pt")
        tensor, receipt = safe_load_configuration(label, path)
        links, fro = _link_diagnostics(tensor)
        plaquettes = _periodic_plaquettes(tensor)
        creutz = _identity_creutz(tensor)
        residuals[label] = fro
        plaquettes_by_config[label] = plaquettes
        creutz_by_config[label] = creutz
        records[label] = {
            "source_receipt": receipt,
            "link_diagnostics": links,
            "periodic_plaquette_mean_ReTr_over_3": plaquettes,
            "overall_periodic_plaquette_mean_ReTr_over_3": float(np.mean(list(plaquettes.values()))),
            "identity_kernel_single_config_creutz": creutz,
        }
        del tensor
    _plot(output, residuals, plaquettes_by_config)
    _plot_identity_creutz(output, creutz_by_config)

    source_refs = {
        "lattice2025_commit": SOURCE_COMMIT,
        "lattice2025_readme": f"https://github.com/simon-pfahler/LATTICE2025/blob/{SOURCE_COMMIT}/README.md",
        "lattice2025_tensor_loader": f"https://github.com/simon-pfahler/LATTICE2025/blob/{SOURCE_COMMIT}/spectrum.py",
        "qcd_ml_hop_source_commit": QCD_ML_COMMIT,
        "qcd_ml_hop_source": f"https://github.com/daknuett/qcd_ml/blob/{QCD_ML_COMMIT}/src/qcd_ml/base/hop.py",
        "zenodo_record": "https://zenodo.org/records/17494830",
        "config_paths": {
            label: f"https://github.com/simon-pfahler/LATTICE2025/blob/{SOURCE_COMMIT}/configs/16c32/{label}.pt"
            for label in AUDIT_CONFIGS
        },
        "selected_configuration_ids": [
            {"id": 282, "topological_charge": 0},
            {"id": 472, "topological_charge": 2},
            {"id": 329, "topological_charge": 4},
            {"id": 591, "topological_charge": 8},
        ],
        "audited_labels": list(AUDIT_CONFIGS),
    }
    summary: dict[str, object] = {
        "schema": "wilson-public-selected-config-link-audit-v2",
        "status": "PUBLIC_TOPOLOGY_SELECTED_CONFIGS_DIAGNOSTIC_ONLY",
        "physical_score": None,
        "certified": False,
        "source_gate": {"planned": len(AUDIT_CONFIGS), "valid": len(records), "failed": 0,
                        "abstained": 0, "unit": "individually selected config byte/format receipt"},
        "audited_configuration_count": len(records),
        "audited_configurations": records,
        "periodic_boundary_assumption": "conditional development diagnostic using qcd_ml torch.roll shifts",
        "sample_design": "three of four topology-stratified configurations selected for a machine-learning study; these are not an ordered representative Markov-chain sample",
        "not_a_physical_denominator": True,
        "lane_coverage": {
            "C_finite_T_creutz_chi_2_5": "identity-kernel single-config rectangles measured only; no spatial stout kernel or ensemble Wilson-loop estimator",
            "F_absolute_ground_state_force": "not measured; no matched Nt=16 chain, matrices, spectrum, or contamination receipt",
        },
        "source_refs": source_refs,
    }
    protocol = {
        "schema": "wilson-public-selected-config-audit-protocol-v2",
        "method": "per-config ZIP CRC and SHA checks; strict non-executing pickle opcode inspection; complex128 link Gram/determinant diagnostics; conditional periodic plaquette means and identity-kernel rectangular Wilson loops",
        "audited_labels": list(AUDIT_CONFIGS),
        "expected_tensor_shape": list(EXPECTED_SHAPE),
        "expected_tensor_strides": list(EXPECTED_STRIDES),
        "expected_members_pattern": [f"<Q-label>/{suffix}" for suffix in MEMBER_SUFFIXES],
        "pickle_execution": "never; only pickletools.genops used to inspect allow-listed metadata opcodes",
        "axis_convention": "U[mu,x,y,z,t,color,color], established from the pinned upstream spectrum.py and qcd_ml.base.hop.py source",
        "plaquette_formula": "ReTr[U_mu(x) U_nu(x+mu) U_mu(x+nu)^dagger U_nu(x)^dagger]/3",
        "identity_creutz_formula": "-log W36 - log W25 + log W35 + log W26, using all translations and three spatial orientations separately for each selected config",
        "stout_smearing_applied": False,
        "scope_limit": "three topology-selected public configurations; not a chain estimator, matched Nt pair, statistical interval, contamination bound, or physical certification",
        "source_receipts": {label: rec["source_receipt"] for label, rec in records.items()},
        "source_refs": source_refs,
        "script_sha256": sha256(Path(__file__)),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    provenance_lines = [
        f"|{label}|{rec['source_receipt']['configuration_id']}|{rec['source_receipt']['topological_charge']}|{rec['source_receipt']['input_sha256']}|{rec['source_receipt']['github_git_blob_sha1']}|"
        for label, rec in records.items()
    ]
    residual_lines = [
        f"|{label}|{rec['link_diagnostics']['unitarity_frobenius']['p50']:.4e}|"
        f"{rec['link_diagnostics']['unitarity_frobenius']['p99']:.4e}|"
        f"{rec['link_diagnostics']['unitarity_frobenius']['max']:.4e}|"
        f"{rec['link_diagnostics']['determinant_abs_error']['max']:.4e}|"
        f"{tuple(rec['link_diagnostics']['unitarity_frobenius_worst_index_mu_x_y_z_t'])}|"
        for label, rec in records.items()
    ]
    loop_lines = [
        f"|{label}|{loop['loop_means_ReTr_over_3']['W25']:.8f}|"
        f"{loop['loop_means_ReTr_over_3']['W26']:.8f}|"
        f"{loop['loop_means_ReTr_over_3']['W35']:.8f}|"
        f"{loop['loop_means_ReTr_over_3']['W36']:.8f}|"
        f"{loop['chi_2_5_single_config']:.8f}|"
        f"{loop['direct_path_crosscheck']['valid']}/{loop['direct_path_crosscheck']['planned']}|"
        for label, loop in creutz_by_config.items()
    ]
    lines = [
        "# Public LATTICE2025 topology-selected configs: byte, link and loop diagnostics",
        "",
        "**Development diagnostics only.** Three public, topology-selected `16^3 x 32` gauge configurations are byte-verified and inspected. No pickle was executed. They are selected for a machine-learning demonstration, not an ordered representative Markov chain; none of the values below is an ensemble estimate or a Wilson physical score.",
        "",
        "## Provenance and format",
        "",
        f"The files are from [LATTICE2025 commit {SOURCE_COMMIT}]({source_refs['lattice2025_readme']}); its README lists four test configurations (282/Q=0, 472/Q=2, 329/Q=4, 591/Q=8). This report audited Q0/282, Q2/472 and Q8/591; Q4/329 bytes are not included in this run. Zenodo identifies the selected ensemble as quenched Wilson plaquette `beta=6.0`, `16^3 x 32` and labels it as selected for machine-learning purposes ([record 17494830]({source_refs['zenodo_record']})).",
        "",
        "|file|config ID|Q label|SHA-256|Git blob SHA-1|",
        "|---|---:|---:|---|---|",
        *provenance_lines,
        "",
        f"Each pinned tensor is little-endian complex128 with shape `{EXPECTED_SHAPE}` and {math.prod(EXPECTED_SHAPE[:5]):,} link matrices. ZIP members, CRC, pickle opcode/global allow-list, tensor payload lengths and exact pinned file hashes were checked per file. The pickle metadata was inspected using `pickletools`; it was never deserialized or executed.",
        "",
        f"The pinned [`spectrum.py`]({source_refs['lattice2025_tensor_loader']}) takes lattice sizes from `U.shape[1:5]`; pinned [`qcd_ml hop.py`]({source_refs['qcd_ml_hop_source']}) uses `U[mu]` and periodic `torch.roll` shifts. Together these support axis order `U[mu,x,y,z,t,color,color]` for this development calculation.",
        "",
        "## Link integrity diagnostics",
        "",
        "|config|unitarity Frobenius median|p99|max|maximum `|det(U)-1|`|worst `(mu,x,y,z,t)`|",
        "|---|---:|---:|---:|---:|---|",
        *residual_lines,
        "",
        "All stored values are finite. The residuals are binary64 summaries, not directed-rounding certificates or an externally reviewed SU(3) tolerance. The per-link residual distributions and periodic plaquette means by plane are shown below.",
        "",
        "![Selected configurations: link residuals and periodic plaquettes](link_diagnostics.png)",
        "",
        "## Identity-kernel Creutz geometry smoke",
        "",
        "Using direction 3 as time, all periodic translations, and three spatial orientations, the unsmeared loop means entering the frozen geometry are:",
        "",
        "|config|W25|W26|W35|W36|single-config identity `chi(2,5)`|direct path cross-check|",
        "|---|---:|---:|---:|---:|---:|---:|",
        *loop_lines,
        "",
        "For each config, an explicit path walker is compared with the vectorized contour for 36 start/orientation/size cases. This only checks periodic link indexing and the algebraic Creutz stencil. No smearing is applied: selected C uses `spatial_stout_rho0.10_n5`, ensemble means, dependence/coverage calibration and its precision gate. The single-config identity values are not the primary C estimator and do not enter its inference.",
        "",
        "![Identity-kernel loops and Creutz values](identity_creutz_smoke.png)",
        "",
        "## Task boundaries and next work",
        "",
        "- **Wilson C:** the geometry smoke is now source-backed for three selected files, but a stout implementation/source convention and a representative chain with source IDs are still needed. Continue only with audited kernel bytes/update order and compatible ordered ensemble inputs; preserve planned/valid/failed/abstained denominators and calibrate the paired four-loop estimator.",
        "- **Wilson F:** no matched `Nt=16/32` matrices, common spectrum, thermal/mixed contamination receipts, positive force lower bound, or error-budget evidence was created.",
        "- **Optimize D11:** the pinned bytes are used separately for the CPU slice smoke in `tasks/optimize_gaussian/d11_public_config_smoke_20261201_v1/README.md`; its caller cap is not a certified source bound. D04 reference, D06 paired bounded-risk, and trainable-W versus both SLSQP and fixed degree-4 Chebyshev remain open.",
        "- **Pion:** these are gauge-only `Nt=32` files, not frozen `S16T16, kappa=0.14` valence PP/A4P, anchor, or E-reference data.",
        "",
        "Reproduce from the repository root with `python -m tasks.wilson_loop.public_selected_config_audit` after placing the three hash-pinned convenience files in `data/wilson/lattice2025_16c32/`. The output path is no-clobber; input files stay outside this report. Source, hashes, denominators and scalar outputs are bound in `protocol.json`, `summary.json` and `artifact_hashes.json`.",
        "",
        "All three research tasks remain `NOT_READY/UNCERTIFIED`, `physical_score=null`; sealed inputs remain closed.",
        "",
    ]
    (output / "README.md").write_text("\n".join(lines))
    snapshot = output / "source_snapshot"
    snapshot.mkdir()
    shutil.copy2(Path(__file__), snapshot / Path(__file__).name)
    artifact_files = [
        "README.md", "summary.json", "protocol.json", "link_diagnostics.png",
        "identity_creutz_smoke.png",
        f"source_snapshot/{Path(__file__).name}",
    ]
    hashes = {name: sha256(output / name) for name in artifact_files}
    (output / "artifact_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    return summary


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    summary = build(args.input, args.output)
    print(json.dumps({
        "status": summary["status"],
        "source_gate": summary["source_gate"],
        "audited_configuration_count": summary["audited_configuration_count"],
        "per_config_link_diagnostics": {
            label: record["link_diagnostics"]
            for label, record in summary["audited_configurations"].items()
        },
        "per_config_identity_chi_2_5": {
            label: record["identity_kernel_single_config_creutz"]["chi_2_5_single_config"]
            for label, record in summary["audited_configurations"].items()
        },
        "physical_score": None,
    }, indent=2))


if __name__ == "__main__":
    main()
