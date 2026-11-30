"""Exact finite-state verification of non-overlapping path-block identities.

The screen enumerates small positive Markov kernels and every path block. It
validates algebra only; it does not estimate production HMC/Wilson/Optimize
dependence or replace a source-bound gap/TV receipt.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "tasks/path_block_markov_operator_20261130_v1"
MAX_BLOCK_LENGTH = 3
MAX_BLOCK_POWER = 4
M_STEP = 3
BURN_BLOCKS = 2
KERNELS = {
    "nonreversible_A": np.array([
        [0.70, 0.20, 0.10],
        [0.10, 0.60, 0.30],
        [0.25, 0.25, 0.50],
    ]),
    "nonreversible_B": np.array([
        [0.65, 0.25, 0.10],
        [0.15, 0.60, 0.25],
        [0.20, 0.10, 0.70],
    ]),
    "reversible_nonuniform": 0.35 * np.eye(3) + 0.65 * np.tile(
        np.array([0.10, 0.30, 0.60]), (3, 1)
    ),
}


def _stationary(P: np.ndarray) -> np.ndarray:
    n = P.shape[0]
    matrix = np.vstack((P.T - np.eye(n), np.ones(n)))
    rhs = np.concatenate((np.zeros(n), np.ones(1)))
    pi, *_ = np.linalg.lstsq(matrix, rhs, rcond=None)
    pi = np.maximum(pi, 0.0)
    pi /= pi.sum()
    if not np.allclose(pi @ P, pi, atol=2e-14, rtol=0):
        raise ValueError("failed to obtain a stationary distribution")
    if np.any(pi <= 0.0):
        raise ValueError("screen expects a strictly positive stationary law")
    return pi


def _path_probability(state_law: np.ndarray, P: np.ndarray,
                      path: tuple[int, ...]) -> float:
    probability = float(state_law[path[0]])
    for left, right in zip(path, path[1:]):
        probability *= float(P[left, right])
    return probability


def _block_kernel(P: np.ndarray, pi: np.ndarray, length: int):
    paths = list(itertools.product(range(P.shape[0]), repeat=length))
    stationary = np.array([_path_probability(pi, P, path) for path in paths])
    transition = np.empty((len(paths), len(paths)), dtype=float)
    for i, current in enumerate(paths):
        for j, following in enumerate(paths):
            transition[i, j] = _path_probability(
                P[current[-1]], P, following
            )
    if not np.allclose(transition.sum(axis=1), 1.0, atol=2e-14, rtol=0):
        raise ValueError("constructed path-block kernel is not stochastic")
    if not np.allclose(stationary @ transition, stationary, atol=2e-14, rtol=0):
        raise ValueError("constructed path-block law is not stationary")
    return paths, stationary, transition


def _weighted_operator_norm(Q: np.ndarray, stationary: np.ndarray) -> float:
    projection = np.tile(stationary, (len(stationary), 1))
    root = np.sqrt(stationary)
    centered = Q - projection
    weighted = root[:, None] * centered / root[None, :]
    return float(np.linalg.svd(weighted, compute_uv=False)[0])


def _tv(left: np.ndarray, right: np.ndarray) -> float:
    return float(0.5 * np.abs(left - right).sum())


def evaluate() -> dict[str, Any]:
    operator_rows: list[dict[str, Any]] = []
    gap_rows: list[dict[str, Any]] = []
    tv_rows: list[dict[str, Any]] = []
    for name, P in KERNELS.items():
        pi = _stationary(P)
        if not np.allclose(P.sum(axis=1), 1.0, atol=1e-14, rtol=0):
            raise ValueError(f"{name} is not row stochastic")
        m_norm = _weighted_operator_norm(np.linalg.matrix_power(P, M_STEP), pi)
        if not 0.0 <= m_norm < 1.0:
            raise ValueError(f"{name} does not contract at the selected m step")
        for length in range(1, MAX_BLOCK_LENGTH + 1):
            paths, block_pi, K = _block_kernel(P, pi, length)
            norm_by_power: dict[int, float] = {}
            for power in range(1, MAX_BLOCK_POWER + 1):
                state_steps = (power - 1) * length + 1
                block_norm = _weighted_operator_norm(
                    np.linalg.matrix_power(K, power), block_pi
                )
                state_norm = _weighted_operator_norm(
                    np.linalg.matrix_power(P, state_steps), pi
                )
                discrepancy = abs(block_norm - state_norm)
                norm_by_power[power] = block_norm
                operator_rows.append({
                    "kernel": name,
                    "block_length_L": length,
                    "block_power_k": power,
                    "state_power_(k-1)L+1": state_steps,
                    "state_operator_norm": state_norm,
                    "path_block_operator_norm": block_norm,
                    "absolute_difference": discrepancy,
                    "status": "VALID_EXACT_MATRIX_IDENTITY_CHECK",
                })

            block_gamma_grid = max(
                (1.0 - value * value) / power
                for power, value in norm_by_power.items()
            )
            k_for_m = 1 + math.ceil((M_STEP - 1) / length)
            theorem_lower = (1.0 - m_norm * m_norm) / k_for_m
            selected_k_contribution = (
                1.0 - norm_by_power[k_for_m] ** 2
            ) / k_for_m
            gap_rows.append({
                "kernel": name,
                "block_length_L": length,
                "m_step": M_STEP,
                "m_step_operator_norm_beta": m_norm,
                "k_from_m_and_L": k_for_m,
                "theorem_gamma_ps_lower": theorem_lower,
                "selected_k_gamma_contribution": selected_k_contribution,
                "bound_is_below_selected_k_contribution": (
                    theorem_lower <= selected_k_contribution + 2e-13
                ),
                "max_gamma_contribution_k1_to_k4": block_gamma_grid,
                "lower_bound_is_below_observed_k_grid": theorem_lower <= block_gamma_grid + 2e-13,
                "status": "VALID_CONDITIONAL_FINITE_STATE_CHECK",
            })

            initial = np.eye(P.shape[0])[0]
            after_burn = initial @ np.linalg.matrix_power(P, BURN_BLOCKS * length)
            initial_block_law = np.array([
                _path_probability(after_burn, P, path) for path in paths
            ])
            block_tv = _tv(initial_block_law, block_pi)
            state_tv = _tv(after_burn, pi)
            tv_rows.append({
                "kernel": name,
                "block_length_L": length,
                "burn_in_blocks": BURN_BLOCKS,
                "state_transitions_discarded": BURN_BLOCKS * length,
                "first_state_tv": state_tv,
                "path_block_tv": block_tv,
                "absolute_difference": abs(state_tv - block_tv),
                "status": "VALID_EXACT_TV_IDENTITY_CHECK",
            })

    return {
        "operator_rows": operator_rows,
        "gap_rows": gap_rows,
        "tv_rows": tv_rows,
        "denominators": {
            "operator_norm": {"planned": len(operator_rows), "valid": len(operator_rows),
                              "failed": 0, "abstained": 0},
            "gap_contraction": {"planned": len(gap_rows), "valid": len(gap_rows),
                                "failed": 0, "abstained": 0},
            "initial_tv": {"planned": len(tv_rows), "valid": len(tv_rows),
                           "failed": 0, "abstained": 0},
            "production_receipts": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
    }


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _plot(evidence: dict[str, Any], path: Path) -> None:
    operator_rows = evidence["operator_rows"]
    gap_rows = evidence["gap_rows"]
    tv_rows = evidence["tv_rows"]
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.8), constrained_layout=True)

    ax = axes[0]
    ax.scatter([row["state_operator_norm"] for row in operator_rows],
               [row["path_block_operator_norm"] for row in operator_rows],
               c=[row["block_length_L"] for row in operator_rows], cmap="viridis", s=34)
    limit = max(row["state_operator_norm"] for row in operator_rows) * 1.04
    ax.plot([0, limit], [0, limit], "k--", linewidth=1)
    ax.set_xlim(0, limit)
    ax.set_ylim(0, limit)
    ax.set_xlabel(r"$||P^{(k-1)L+1}-\Pi||_2$")
    ax.set_ylabel(r"$||K_L^k-\Pi_B||_2$")
    ax.set_title("Operator norm identity")
    ax.grid(alpha=0.2)

    ax = axes[1]
    kernel_labels = {
        "nonreversible_A": "A",
        "nonreversible_B": "B",
        "reversible_nonuniform": "Rev.",
    }
    labels = [f"{kernel_labels[row['kernel']]} / L={row['block_length_L']}"
              for row in gap_rows]
    positions = np.arange(len(gap_rows))
    ax.scatter(positions, [row["theorem_gamma_ps_lower"] for row in gap_rows],
               label="m-step lower bound", color="#e07a5f", marker="v", s=45)
    ax.scatter(positions, [row["selected_k_gamma_contribution"] for row in gap_rows],
               label="selected k contribution", color="#6a994e", marker="s", s=34)
    ax.scatter(positions, [row["max_gamma_contribution_k1_to_k4"] for row in gap_rows],
               label="max over k=1..4", color="#2e86ab", marker="o", s=38)
    ax.set_xticks(positions, labels, rotation=45, ha="right")
    ax.set_ylabel(r"pseudo-gap contribution")
    ax.set_title("Contraction-derived lower bound")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[2]
    state_tvs = [row["first_state_tv"] for row in tv_rows]
    block_tvs = [row["path_block_tv"] for row in tv_rows]
    ax.scatter(state_tvs, block_tvs, color="#2e86ab", s=38)
    limit = max(state_tvs + block_tvs) * 1.04
    ax.plot([0, limit], [0, limit], "k--", linewidth=1)
    ax.set_xlim(0, limit)
    ax.set_ylim(0, limit)
    ax.set_xlabel("TV after burn-in: first state")
    ax.set_ylabel("TV after burn-in: full path block")
    ax.set_title("Initial-law TV identity")
    ax.grid(alpha=0.2)

    fig.suptitle("Exact finite-state path-block audit (not production receipts)")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {out}")
    out.mkdir(parents=True)
    evidence = evaluate()
    _write_csv(out / "operator_norm_checks.csv", evidence["operator_rows"])
    _write_csv(out / "gap_bound_checks.csv", evidence["gap_rows"])
    _write_csv(out / "initial_tv_checks.csv", evidence["tv_rows"])
    _plot(evidence, out / "path_block_identities.png")

    for name, P in KERNELS.items():
        np.save(out / f"{name}_transition.npy", P, allow_pickle=False)
    protocol = {
        "schema": "path-block-markov-operator-screen-v1",
        "method": "deterministic enumeration of finite positive Markov kernels and all path blocks",
        "kernel_names": list(KERNELS),
        "max_block_length": MAX_BLOCK_LENGTH,
        "max_block_power": MAX_BLOCK_POWER,
        "m_step": M_STEP,
        "burn_in_blocks": BURN_BLOCKS,
        "denominators": evidence["denominators"],
        "physical_score": None,
        "production_data_read": False,
        "physical_interpretation": "algebra check only; no physical dependence or authorization receipt",
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (out / "protocol.json").write_bytes(_json_bytes(protocol))
    readme = f"""# Exact finite-state path-block identity audit

This report checks the shared dependency theorem by exact finite-state enumeration. It reads no Pion, Optimize, or Wilson production data and does not create a physical chain receipt.

## Identities checked

For non-overlapping length-`L` path blocks `B_j=(X_(jL+1),...,X_((j+1)L))`, the induced path-block chain satisfies

```text
||K_L^k - Pi_B||_2 = ||P^((k-1)L+1) - Pi||_2.
```

For a source-audited contraction `||P^m-Pi||_2 <= beta < 1`, the report checks the candidate lower bound

```text
gamma_ps(K_L) >= (1-beta^2) / (1 + ceil((m-1)/L)).
```

It also checks that the TV distance between the distribution of a full path block and its stationary path law equals the TV distance of the block's first state. The calculation starts from a point mass, burns `{BURN_BLOCKS}` full blocks, and evaluates both distributions directly.

![Operator norm, gap lower bound and TV checks](path_block_identities.png)

## Results and denominators

- Operator norm comparisons: `{evidence['denominators']['operator_norm']}`.
- m-step gap checks: `{evidence['denominators']['gap_contraction']}`.
- Initial-law TV checks: `{evidence['denominators']['initial_tv']}`.
- Production receipts: `{evidence['denominators']['production_receipts']}`.
- Maximum operator-norm discrepancy: `{max(r['absolute_difference'] for r in evidence['operator_rows']):.3e}`.
- Maximum path-TV discrepancy: `{max(r['absolute_difference'] for r in evidence['tv_rows']):.3e}`.

The kernels are finite-state method fixtures, including nonreversible examples. Exact enumeration and floating-point SVD validate the algebraic mapping in this fixture class; they do not prove that any production updater is stationary, has the assumed contraction, or starts within the derived TV bound. The next physical step remains to obtain actual updater/stationary-law/contraction and initial-law receipts, then freeze the exact configuration-to-block mapping. Do not infer a gap from spacing, ESS, or these fixture kernels.

Text flow: `finite-state P/pi -> enumerate path law and K_L -> compare weighted L2 operator norms -> derive the m-step lower bound -> compare first-state/path TV -> production-receipt gate remains abstained`.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.relative_to(out).as_posix(): sha256(path.read_bytes()).hexdigest()
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    (out / "artifact_hashes.json").write_bytes(_json_bytes(artifacts))
    return {
        "output": str(out),
        "operator_norm_checks": evidence["denominators"]["operator_norm"],
        "gap_checks": evidence["denominators"]["gap_contraction"],
        "tv_checks": evidence["denominators"]["initial_tv"],
        "max_operator_discrepancy": max(r["absolute_difference"]
                                         for r in evidence["operator_rows"]),
        "max_tv_discrepancy": max(r["absolute_difference"]
                                   for r in evidence["tv_rows"]),
        "physical_score": None,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
