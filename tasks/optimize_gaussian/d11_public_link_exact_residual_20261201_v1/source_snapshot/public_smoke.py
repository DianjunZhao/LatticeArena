"""Run the CPU D11 operator on one pinned public Q0 spatial timeslice.

This is a real-byte reader/operator smoke check. It is not a trained arm,
production RunSpec, risk comparison, exact-rounding certificate, or GPU result.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.chebyshev_baseline import (
    apply_gaussian_sandwich_cpu,
    approximate_unitarity_spectral_parameters,
)
from tasks.wilson_loop.public_selected_config_audit import (
    DEFAULT_INPUT as DEFAULT_SOURCE,
    safe_load_q0,
)


ROOT = Path(__file__).resolve().parents[2]
TASK = Path(__file__).resolve().parent
DEFAULT_OUT = TASK / "d11_public_config_smoke_20261201_v1"
CONTROL_POINTS = [0.20, 0.40, 0.60, 0.80, 1.00]
RESIDUAL_CAP = 1e-7
ALPHA = 0.1
STEPS = 2
SEED = 20261201


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def convert_spatial_slice(u: np.ndarray, t: int) -> np.ndarray:
    """Map source U[mu,x,y,z,t,c,c] to code links[d,z,y,x,c,c]."""
    if u.shape != (4, 16, 16, 16, 32, 3, 3):
        raise ValueError(f"unexpected source tensor shape {u.shape!r}")
    if t < 0 or t >= 32:
        raise ValueError("time slice must be in [0, 31]")
    return np.stack([
        u[d, :, :, :, t, :, :].transpose(2, 1, 0, 3, 4)
        for d in range(3)
    ])


def per_time_residuals(u: np.ndarray) -> np.ndarray:
    """Return max per-link Frobenius ||U†U-I|| on spatial links at each t."""
    result = []
    eye = np.eye(3, dtype=np.complex128)
    for t in range(u.shape[4]):
        spatial = u[:3, :, :, :, t, :, :]
        gram = np.einsum("...ji,...jk->...ik", spatial.conj(), spatial, optimize=True)
        residual = np.sqrt(np.sum(np.abs(gram - eye) ** 2, axis=(-2, -1)))
        result.append(float(residual.max()))
    return np.asarray(result)


def build(source: Path = DEFAULT_SOURCE, output: Path = DEFAULT_OUT) -> dict[str, object]:
    output.mkdir(parents=True, exist_ok=False)
    u, source_receipt = safe_load_q0(source)
    residual_by_t = per_time_residuals(u)
    selected_t = 0
    links = convert_spatial_slice(u, selected_t)
    rng = np.random.default_rng(SEED)
    field = (rng.standard_normal((16, 16, 16, 3, 1))
             + 1j * rng.standard_normal((16, 16, 16, 3, 1))) / np.sqrt(2.0)
    spectral = approximate_unitarity_spectral_parameters(RESIDUAL_CAP)
    result_field = apply_gaussian_sandwich_cpu(
        CONTROL_POINTS, links, field, alpha=ALPHA, steps=STEPS,
        unitarity_residual_bound=RESIDUAL_CAP,
    )
    input_norm = float(np.linalg.norm(field))
    output_norm = float(np.linalg.norm(result_field))
    source_script = Path(__file__)
    reader_script = TASK.parent / "wilson_loop/public_selected_config_audit.py"
    copied_sources = {
        "d11_public_config_smoke.py": source_script,
        "chebyshev_baseline.py": TASK / "chebyshev_baseline.py",
        "features.py": TASK / "features.py",
        "kernels.py": TASK / "kernels.py",
        "core_numerics.py": ROOT / "core/numerics.py",
        "public_selected_config_audit.py": reader_script,
    }

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
    axes[0].plot(np.arange(32), residual_by_t, marker="o", markersize=3,
                 linewidth=1.0, color="#356a9a")
    axes[0].axhline(RESIDUAL_CAP, linestyle="--", color="#c33c54",
                    label=f"caller cap={RESIDUAL_CAP:.1e}")
    axes[0].set_yscale("log")
    axes[0].set(xlabel="source time slice t",
                ylabel=r"max spatial-link $\|U^\dagger U-I\|_F$",
                title="Full-source spatial-link residual screen")
    axes[0].legend(fontsize=8)
    bars = axes[1].bar(["input field", "G²P₄G² output"],
                       [input_norm, output_norm], color=["#8da0cb", "#65a765"])
    axes[1].bar_label(bars, fmt="%.3e", padding=3, fontsize=9)
    axes[1].set(ylabel="L2 norm (complex field)",
                title="One deterministic CPU smoke at t=0")
    axes[1].text(.02, .97,
                 f"y expansion d={spectral['y_expansion']:.2e}\n"
                 "arbitrary in-domain controls; not trained",
                 transform=axes[1].transAxes, va="top", fontsize=8)
    fig.suptitle("Pinned public Q0 bytes; development-only operator smoke")
    fig.savefig(output / "d11_public_link_smoke.png", dpi=180)
    plt.close(fig)

    source_hashes = {name: sha256(path) for name, path in copied_sources.items()}
    summary: dict[str, object] = {
        "schema": "optimize-d11-public-config-smoke-v1",
        "status": "REAL_PUBLIC_LINK_CPU_SMOKE_ONLY",
        "physical_score": None,
        "certified": False,
        "data_access": "one public, topology-selected Q0 configuration; no sealed or local production data",
        "source_receipt": source_receipt,
        "source_layout": "U[mu,x,y,z,t,color,color]",
        "operator_layout": "links[d,z,y,x,color,color], d=(x,y,z); field[z,y,x,color,nrhs]",
        "time_slice_residual_screen": {
            "spatial_directions": [0, 1, 2],
            "time_slice_count": 32,
            "max_spatial_link_frobenius_residual_by_t": residual_by_t.tolist(),
            "worst_over_all_time_slices": float(residual_by_t.max()),
            "caller_supplied_residual_cap": RESIDUAL_CAP,
            "cap_over_worst_observed_frobenius_ratio": float(RESIDUAL_CAP / residual_by_t.max()),
            "cap_is_certified": False,
        },
        "cpu_operator_smoke": {
            "time_slice": selected_t,
            "control_points": CONTROL_POINTS,
            "alpha": ALPHA,
            "steps": STEPS,
            "rng_seed": SEED,
            "field_shape": list(field.shape),
            "input_norm": input_norm,
            "output_norm": output_norm,
            "output_over_input_norm": output_norm / input_norm,
            "expanded_spectral_parameters": spectral,
        },
        "source_hashes": source_hashes,
        "interpretation": "Real-byte parser and one time-slice matrix-free CPU application only; does not estimate learned-smear risk, compare SLSQP or fixed degree-4 Chebyshev on a shared objective, or validate production/GPU arithmetic.",
    }
    protocol = {
        "schema": "optimize-d11-public-config-smoke-protocol-v1",
        "source_configuration": "LATTICE2025 configs/16c32/Q0.pt, pinned via safe ZIP parser and Git blob/SHA256",
        "conversion": "source direction x/y/z arrays (x,y,z) transposed to the repository's (z,y,x) storage axes; time is sliced explicitly",
        "residual_route": "all spatial links on all 32 source time slices screened by float64 Frobenius Gram residual; a caller cap 1e-7 is supplied to the existing approximate-unitarity CPU guard",
        "operator": "existing apply_gaussian_sandwich_cpu; G^2 P4(H) G^2; arbitrary monotone controls and deterministic random field",
        "scope_limit": "the observed floating residual and caller cap are not a directed-rounding bound or independent SU(3) review; one config/slice cannot calibrate the objective, D04 reference, D06 paired bounded-risk or either requested comparison",
        "source_receipt": source_receipt,
        "source_hashes": source_hashes,
        "artifact_script_sha256": sha256(source_script),
    }
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (output / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")
    lines = [
        "# D11 public Q0 real-link CPU smoke",
        "",
        "**Real public input bytes, one CPU operator application.** This demonstrates that the pinned Q0 tensor can be mapped into the existing `(direction,z,y,x,color,color)` reader layout and accepted by its opt-in approximate-unitarity guard. It does not train or score an arm; `physical_score=null`.",
        "",
        "## Source and conversion",
        "",
        f"The source is the byte-pinned LATTICE2025 `configs/16c32/Q0.pt` file, SHA-256 `{source_receipt['input_sha256']}`. The shared strict ZIP reader does not execute pickle. Source axes are `(direction,x,y,z,t,color,color)`; the D11 helper expects three spatial directions with site axes `(z,y,x)`, so each spatial slice is explicitly transposed and time slice `t=0` is selected. The residual screen includes the three spatial link directions at all 32 source times.",
        "",
        "## Numeric smoke",
        "",
        f"The maximum observed spatial-link Frobenius Gram residual across all times is `{residual_by_t.max():.6e}`. The smoke passes caller cap `{RESIDUAL_CAP:.1e}` to the helper, about `{RESIDUAL_CAP / residual_by_t.max():.2f}x` this floating diagnostic. The cap is not an outward-rounded or independently certified source bound. On `t=0`, the existing CPU `G²P₄(H)G²` helper accepted a deterministic complex field (seed `{SEED}`), controls `{CONTROL_POINTS}`, `alpha={ALPHA}`, `steps={STEPS}`; input norm `{input_norm:.6e}`, output norm `{output_norm:.6e}`. These controls are an arbitrary valid-domain smoke value, not a trained model or calibrated filter.",
        "",
        "![D11 public-link smoke diagnostics](d11_public_link_smoke.png)",
        "",
        "Figure: left, maximum spatial-link Gram Frobenius residual at each of the 32 times; dashed line, analyst-supplied CPU guard cap. Right, deterministic field norm before and after one D11 helper call. Neither panel estimates physics risk.",
        "",
        "## Remaining D11 and Optimize gates",
        "",
        "This advances the source-byte and layout smoke only. The residual arithmetic still needs directed enclosure and independent SU(3)/determinant review. The Q0 configuration is topology-selected and cannot supply independent blocks. D04 candidate-blind PP/A4P reference, D06 paired planned macroblocks/chain calibration and full setup/solve/recovery costs, and both trainable-W comparisons (same-budget SLSQP and fixed degree-4 Chebyshev) remain unmeasured. No GPU/MPI, production evaluator, sealed input, or blind split was used.",
        "",
        "Reproduce from repository root: `python -m tasks.optimize_gaussian.d11_public_config_smoke`. The output path is no-clobber. `protocol.json` and `summary.json` bind the source and CPU call; `artifact_hashes.json` records the report and copied source files.",
        "",
    ]
    (output / "README.md").write_text("\n".join(lines))
    snap = output / "source_snapshot"
    snap.mkdir()
    for name, path in copied_sources.items():
        shutil.copy2(path, snap / name)
    files = [
        "README.md", "summary.json", "protocol.json", "d11_public_link_smoke.png",
        *[f"source_snapshot/{name}" for name in copied_sources],
    ]
    (output / "artifact_hashes.json").write_text(json.dumps(
        {name: sha256(output / name) for name in files}, indent=2,
    ) + "\n")
    return summary


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    summary = build(args.source, args.output)
    print(json.dumps({
        "status": summary["status"],
        "worst_spatial_residual": summary["time_slice_residual_screen"]["worst_over_all_time_slices"],
        "cpu_operator_smoke": summary["cpu_operator_smoke"],
        "physical_score": None,
    }, indent=2))


if __name__ == "__main__":
    main()
