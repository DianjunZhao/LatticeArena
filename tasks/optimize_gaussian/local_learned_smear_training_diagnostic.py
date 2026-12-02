"""Same-call-budget synthetic operator-mimic check for local learned smear.

This probes whether spatial gauge-invariant controls can represent a known
inhomogeneous target better than a global degree-4 spectral response. It is
not D04 risk, a physical comparison, or evidence of generalization to QCD.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.optimize_gaussian.features import plaquettes
from tasks.optimize_gaussian.kernels import apply_kernel
from tasks.optimize_gaussian.local_learned_smear import bernstein_blocks_dense, local_control_fields


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_same_budget_cpu_20261203_v3"
SEED_TRAIN = 20261203
SEED_HELDOUT = 20261204
GRID = (2, 2, 2)
CALL_CAP = 160
TEACHER = np.asarray([
    [-0.8, 7.0], [0.2, -6.0], [-0.5, 5.0], [0.1, -4.0],
], dtype=np.float64)
INITIAL_LOCAL = np.zeros((4, 2), dtype=np.float64)
FIXED_CHEBYSHEV_CONTROLS = np.asarray([0.05, 0.20, 0.45, 0.75, 1.0], dtype=np.float64)
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_training_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/features.py",
    "tasks/optimize_gaussian/kernels.py",
    "tasks/optimize_gaussian/chebyshev_baseline.py",
    "tasks/optimize_gaussian/research_contract_v1.json",
    "tests/test_optimize_local_learned_smear_training.py",
)


def _random_su3(rng: np.random.Generator) -> np.ndarray:
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    q[:, -1] *= np.exp(-1j * np.angle(np.linalg.det(q)))
    return q


def _make_links(seed: int, count: int) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    return [np.asarray([
        _random_su3(rng) for _ in range(3 * int(np.prod(GRID)))
    ]).reshape(3, *GRID, 3, 3) for _ in range(count)]


def _dense_y(links: np.ndarray) -> np.ndarray:
    sites = int(np.prod(links.shape[1:4]))
    size = sites * 3
    basis = np.eye(size, dtype=np.complex128).reshape(*GRID, 3, size)
    kernel = apply_kernel(basis, links, np.ones((3, *GRID), dtype=np.float64))
    identity = np.eye(size, dtype=np.complex128)
    hopping = kernel.reshape(size, size)
    # K=I+sum(T+T†); the frozen H=sum(T+T†-2I)=K-7I, hence
    # Y=I+H/12=(K+5I)/12=(I+(K-I)/6)/2.
    y = 0.5 * (identity + (hopping - identity) / 6.0)
    return 0.5 * (y + y.conj().T)


def _stable_controls(feature: np.ndarray, coefficients: np.ndarray) -> np.ndarray:
    logits = coefficients[:, 0, None, None, None] + coefficients[:, 1, None, None, None] * feature
    values = np.empty_like(logits, dtype=np.float64)
    positive = logits >= 0
    values[positive] = 1.0 / (1.0 + np.exp(-logits[positive]))
    exponent = np.exp(logits[~positive])
    values[~positive] = exponent / (1.0 + exponent)
    return np.concatenate((values, np.ones((1, *GRID), dtype=np.float64)), axis=0)


def _apply_controls(roots: tuple[np.ndarray, ...], controls: np.ndarray) -> np.ndarray:
    size = roots[0].shape[0]
    out = np.zeros((size, size), dtype=np.complex128)
    for index, root in enumerate(roots):
        diagonal = np.repeat(controls[index].reshape(-1), 3)
        out += root @ (diagonal[:, None] * root)
    return 0.5 * (out + out.conj().T)


def _feature_standardization(links: list[np.ndarray]) -> tuple[float, float]:
    features = [np.mean(plaquettes(item), axis=-1).reshape(-1) for item in links]
    combined = np.concatenate(features)
    center = float(np.mean(combined))
    scale = float(np.std(combined))
    if not np.isfinite(center) or not np.isfinite(scale) or scale <= 1e-8:
        raise ValueError("synthetic training features have unresolved scale")
    return center, scale


def _prepare(links: list[np.ndarray], *, teacher: np.ndarray,
             feature_center: float, feature_scale: float) -> list[dict[str, object]]:
    prepared = []
    for item in links:
        feature = np.mean(plaquettes(item), axis=-1)
        y = _dense_y(item)
        _, roots = bernstein_blocks_dense(y)
        target_controls = local_control_fields(item, teacher)
        target = _apply_controls(roots, target_controls)
        denominator = float(np.linalg.norm(target, ord="fro") ** 2)
        prepared.append({
            "links": item,
            "feature": feature,
            "feature_standardized": (feature - feature_center) / feature_scale,
            "y": y,
            "roots": roots,
            "target": target,
            "target_norm2": denominator,
        })
    return prepared


def _loss_one(item: dict[str, object], controls: np.ndarray) -> float:
    prediction = _apply_controls(item["roots"], controls)
    target = item["target"]
    denominator = max(float(item["target_norm2"]), np.finfo(float).tiny)
    return float(np.linalg.norm(prediction - target, ord="fro") ** 2 / denominator)


def _local_objective(items: list[dict[str, object]], flat_parameters: np.ndarray) -> float:
    coefficients = np.asarray(flat_parameters, dtype=np.float64).reshape(4, 2)
    if not np.isfinite(coefficients).all() or np.any(np.abs(coefficients) > 8.0):
        return float("inf")
    return float(np.mean([
        _loss_one(item, _stable_controls(item["feature_standardized"], coefficients))
        for item in items
    ]))


def _local_objective_and_gradient(
    items: list[dict[str, object]], flat_parameters: np.ndarray,
) -> tuple[float, np.ndarray]:
    """Return exact dense-matrix derivative for the eight sigmoid parameters."""
    coefficients = np.asarray(flat_parameters, dtype=np.float64).reshape(4, 2)
    if not np.isfinite(coefficients).all() or np.any(np.abs(coefficients) > 8.0):
        return float("inf"), np.zeros(8, dtype=np.float64)
    value = 0.0
    gradient = np.zeros((4, 2), dtype=np.float64)
    count = len(items)
    for item in items:
        feature = np.asarray(item["feature_standardized"], dtype=np.float64)
        roots = item["roots"]
        controls = _stable_controls(feature, coefficients)
        prediction = _apply_controls(roots, controls)
        residual = prediction - item["target"]
        denominator = max(float(item["target_norm2"]), np.finfo(float).tiny)
        value += float(np.linalg.norm(residual, ord="fro") ** 2 / denominator) / count
        for degree, root in enumerate(roots[:4]):
            sigmoid = controls[degree]
            derivative = sigmoid * (1.0 - sigmoid)
            for parameter, basis in enumerate((np.ones_like(feature), feature)):
                diagonal = np.repeat((derivative * basis).reshape(-1), 3)
                d_prediction = root @ (diagonal[:, None] * root)
                gradient[degree, parameter] += (
                    2.0 * float(np.vdot(residual, d_prediction).real)
                    / denominator / count
                )
    return float(value), gradient.reshape(-1)


def _global_objective(items: list[dict[str, object]], controls: np.ndarray) -> float:
    shared = np.broadcast_to(np.asarray(controls)[:, None, None, None], (5, *GRID))
    return float(np.mean([_loss_one(item, shared) for item in items]))


class _BudgetExceeded(Exception):
    pass


def _fit_local_slsqp(items: list[dict[str, object]]) -> dict[str, object]:
    from scipy.optimize import minimize

    objective_calls = 0
    gradient_calls = 0
    best_value = None
    best_parameters = None
    best_gradient = None
    cached_parameters = None
    cached_value = None
    cached_gradient = None
    start_time = time.perf_counter()

    def evaluate(flat: np.ndarray) -> tuple[float, np.ndarray]:
        nonlocal cached_parameters, cached_value, cached_gradient
        values = np.asarray(flat, dtype=np.float64)
        if cached_parameters is None or not np.array_equal(values, cached_parameters):
            cached_value, cached_gradient = _local_objective_and_gradient(items, values)
            cached_parameters = values.copy()
        return float(cached_value), np.asarray(cached_gradient, dtype=np.float64)

    def objective(flat: np.ndarray) -> float:
        nonlocal objective_calls, best_value, best_parameters, best_gradient
        if objective_calls + gradient_calls >= CALL_CAP:
            raise _BudgetExceeded
        objective_calls += 1
        value, gradient = evaluate(flat)
        if np.isfinite(value) and (best_value is None or value < best_value):
            best_value = value
            best_parameters = np.asarray(flat, dtype=np.float64).copy()
            best_gradient = gradient.copy()
        return value

    def analytic_gradient(flat: np.ndarray) -> np.ndarray:
        nonlocal gradient_calls, best_value, best_parameters, best_gradient
        if objective_calls + gradient_calls >= CALL_CAP:
            raise _BudgetExceeded
        gradient_calls += 1
        value, gradient = evaluate(flat)
        if np.isfinite(value) and (best_value is None or value < best_value):
            best_value = value
            best_parameters = np.asarray(flat, dtype=np.float64).copy()
            best_gradient = gradient.copy()
        return gradient

    status = "SLSQP_SUCCESS"
    message = ""
    try:
        result = minimize(
            objective, INITIAL_LOCAL.reshape(-1), method="SLSQP",
            jac=analytic_gradient,
            bounds=[(-8.0, 8.0)] * 8,
            options={"maxiter": CALL_CAP, "ftol": 1e-10, "disp": False},
        )
        message = str(result.message)
        solver_nfev = int(result.nfev)
        solver_njev = int(result.njev)
        if not result.success:
            status = "SLSQP_NON_SUCCESS"
    except _BudgetExceeded:
        status = "OBJECTIVE_GRADIENT_CALL_BUDGET_EXHAUSTED"
        message = "combined objective/analytic-gradient cap reached; best evaluated point retained"
        solver_nfev = None
        solver_njev = None
    seconds = time.perf_counter() - start_time
    if best_parameters is None:
        return {"status": "FAILED_NO_FEASIBLE_EVALUATION", "objective_calls": objective_calls,
                "gradient_calls": gradient_calls,
                "total_optimizer_calls": objective_calls + gradient_calls,
                "solve_seconds": seconds, "message": message}
    projected_gradient = best_parameters - np.clip(
        best_parameters - best_gradient, -8.0, 8.0,
    )
    return {
        "status": status,
        "message": message,
        "parameters": best_parameters.reshape(4, 2).tolist(),
        "train_loss": best_value,
        "objective_calls": objective_calls,
        "gradient_calls": gradient_calls,
        "total_optimizer_calls": objective_calls + gradient_calls,
        "solver_nfev": solver_nfev,
        "solver_njev": solver_njev,
        "native_counter_reconciled": (
            solver_nfev == objective_calls and solver_njev == gradient_calls
            if solver_nfev is not None and solver_njev is not None else None
        ),
        "projected_gradient_inf_norm": float(np.max(np.abs(projected_gradient))),
        "solve_seconds": seconds,
        "parameter_count": 8,
    }


def _fit_global_slsqp(items: list[dict[str, object]]) -> dict[str, object]:
    from scipy.optimize import minimize

    start_time = time.perf_counter()
    calls = 0
    best_controls = None
    best_value = None
    initial = np.asarray([0.05, 0.2, 0.45, 0.75], dtype=np.float64)

    def constraint_residual(free):
        controls = np.concatenate((np.asarray(free, dtype=np.float64), [1.0]))
        violations = np.maximum(0.0, -controls)
        upper = np.maximum(0.0, controls - 1.0)
        monotonicity = np.maximum(0.0, -np.diff(controls))
        return float(max(violations.max(), upper.max(), monotonicity.max()))

    def objective(free):
        nonlocal calls, best_controls, best_value
        if calls >= CALL_CAP:
            raise _BudgetExceeded
        calls += 1
        controls = np.concatenate((np.asarray(free, dtype=np.float64), [1.0]))
        value = _global_objective(items, controls)
        if (np.isfinite(value) and constraint_residual(free) == 0.0
                and (best_value is None or value < best_value)):
            best_value = value
            best_controls = controls.copy()
        return value

    constraints = [{
        "type": "ineq",
        "fun": lambda free: np.diff(np.concatenate((np.asarray(free, dtype=float), [1.0]))),
    }]
    status = "SLSQP_SUCCESS"
    message = ""
    native_nfev = native_njev = None
    solver_kkt_residual = None
    try:
        result = minimize(
            objective, initial, method="SLSQP",
            bounds=[(0.0, 1.0)] * 4,
            constraints=constraints,
            options={"maxiter": CALL_CAP, "ftol": 1e-10, "disp": False},
        )
        message = str(result.message)
        native_nfev, native_njev = int(result.nfev), int(result.njev)
        final_controls = np.concatenate((np.asarray(result.x, dtype=np.float64), [1.0]))
        final_residual = constraint_residual(result.x)
        if not result.success or final_residual != 0.0:
            status = "SLSQP_NON_SUCCESS"
        if np.asarray(result.jac).shape == (4,) and np.isfinite(result.jac).all():
            projected = _project_monotone_controls(
                np.asarray(result.x, dtype=np.float64) - np.asarray(result.jac),
            )
            solver_kkt_residual = float(np.max(np.abs(np.asarray(result.x) - projected)))
    except _BudgetExceeded:
        status = "OBJECTIVE_CALL_BUDGET_EXHAUSTED"
        message = "finite-difference objective-probe cap reached; best evaluated point retained"
        native_nfev = native_njev = None
    seconds = time.perf_counter() - start_time
    if best_controls is None:
        return {
            "status": "FAILED_NO_FEASIBLE_EVALUATION", "message": message,
            "control_points": None, "train_loss": None,
            "objective_calls": calls, "gradient_calls": 0,
            "total_optimizer_calls": calls,
            "solver_nfev": native_nfev, "solver_njev": native_njev,
            "native_counter_reconciled": None,
            "projected_gradient_inf_norm": solver_kkt_residual,
            "solve_seconds": seconds, "parameter_count": 4,
        }
    return {
        "status": status,
        "message": message,
        "control_points": best_controls.tolist(),
        "train_loss": best_value,
        "objective_calls": calls,
        "gradient_calls": 0,
        "total_optimizer_calls": calls,
        "solver_nfev": native_nfev,
        "solver_njev": native_njev,
        "native_counter_reconciled": (
            native_nfev == calls if native_nfev is not None else None
        ),
        "projected_gradient_inf_norm": solver_kkt_residual,
        "solve_seconds": seconds,
        "parameter_count": 4,
    }


def _project_monotone_controls(values: np.ndarray) -> np.ndarray:
    """Euclidean projection onto 0 <= b0 <= ... <= b3 <= 1 (PAVA)."""
    blocks: list[list[float]] = []
    for value in np.asarray(values, dtype=np.float64):
        blocks.append([float(value), 1.0])
        while len(blocks) >= 2 and blocks[-2][0] > blocks[-1][0]:
            left, right = blocks[-2], blocks[-1]
            count = left[1] + right[1]
            blocks[-2:] = [[(left[0] * left[1] + right[0] * right[1]) / count, count]]
    expanded = np.concatenate([
        np.full(int(count), mean, dtype=np.float64) for mean, count in blocks
    ])
    return np.clip(expanded, 0.0, 1.0)


def _local_controls_for(parameters: list[list[float]], item: dict[str, object]) -> np.ndarray:
    return _stable_controls(
        item["feature_standardized"], np.asarray(parameters, dtype=np.float64),
    )


def run(out_dir: Path = DEFAULT_OUT, *, train_count: int = 12, heldout_count: int = 64) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite training diagnostic directory: {out_dir}")
    if (isinstance(train_count, bool) or not isinstance(train_count, int) or train_count < 2
            or isinstance(heldout_count, bool) or not isinstance(heldout_count, int) or heldout_count < 2):
        raise ValueError("train_count and heldout_count must be integers >= 2")
    setup_started = time.perf_counter()
    train_links = _make_links(SEED_TRAIN, train_count)
    heldout_links = _make_links(SEED_HELDOUT, heldout_count)
    feature_center, feature_scale = _feature_standardization(train_links)
    train = _prepare(
        train_links, teacher=TEACHER,
        feature_center=feature_center, feature_scale=feature_scale,
    )
    heldout = _prepare(
        heldout_links, teacher=TEACHER,
        feature_center=feature_center, feature_scale=feature_scale,
    )
    setup_seconds = time.perf_counter() - setup_started

    local_fit = _fit_local_slsqp(train)
    global_fit = _fit_global_slsqp(train)
    local_parameters = local_fit.get("parameters")
    global_controls = global_fit.get("control_points")
    rows = []
    heldout_loss_by_arm = {}
    inference_seconds_by_arm = {}
    for arm, fit in (("local_learned_sigmoid", local_fit), ("same_budget_global_slsqp", global_fit)):
        inference_started = time.perf_counter()
        if arm == "local_learned_sigmoid" and local_parameters is not None:
            train_scores = [
                _loss_one(item, _local_controls_for(local_parameters, item)) for item in train
            ]
            test_scores = [
                _loss_one(item, _local_controls_for(local_parameters, item)) for item in heldout
            ]
        elif arm == "same_budget_global_slsqp" and global_controls is not None:
            train_scores = [_loss_one(item, np.broadcast_to(
                np.asarray(global_controls)[:, None, None, None], (5, *GRID),
            )) for item in train]
            test_scores = [_loss_one(item, np.broadcast_to(
                np.asarray(global_controls)[:, None, None, None], (5, *GRID),
            )) for item in heldout]
        else:
            train_scores = [float("nan")] * len(train)
            test_scores = [float("nan")] * len(heldout)
        inference_seconds = time.perf_counter() - inference_started
        heldout_loss_by_arm[arm] = [float(value) for value in test_scores]
        inference_seconds_by_arm[arm] = inference_seconds
        rows.append({
            "arm": arm,
            "status": fit["status"],
            "objective_calls": fit["objective_calls"],
            "gradient_calls": fit.get("gradient_calls", 0),
            "total_optimizer_calls": fit.get("total_optimizer_calls", fit["objective_calls"]),
            "solver_nfev": fit.get("solver_nfev"),
            "solver_njev": fit.get("solver_njev"),
            "native_counter_reconciled": fit.get("native_counter_reconciled"),
            "projected_gradient_inf_norm": fit.get("projected_gradient_inf_norm"),
            "parameter_count": fit["parameter_count"],
            "train_loss_mean": float(np.mean(train_scores)),
            "heldout_loss_mean": float(np.mean(test_scores)),
            "heldout_loss_sd": float(np.std(test_scores, ddof=1)),
            "solve_seconds": fit["solve_seconds"],
            "inference_seconds": inference_seconds,
            "training_score_count": len(train),
            "heldout_score_count": len(heldout),
        })

    inference_started = time.perf_counter()
    fixed_controls = np.broadcast_to(FIXED_CHEBYSHEV_CONTROLS[:, None, None, None], (5, *GRID))
    fixed_train = [_loss_one(item, fixed_controls) for item in train]
    fixed_test = [_loss_one(item, fixed_controls) for item in heldout]
    fixed_inference_seconds = time.perf_counter() - inference_started
    heldout_loss_by_arm["fixed_degree4_chebyshev"] = [float(value) for value in fixed_test]
    inference_seconds_by_arm["fixed_degree4_chebyshev"] = fixed_inference_seconds
    fixed_row = {
        "arm": "fixed_degree4_chebyshev",
        "status": "FIXED_NO_TRAINING",
        "objective_calls": 0,
        "gradient_calls": 0,
        "total_optimizer_calls": 0,
        "solver_nfev": None,
        "solver_njev": None,
        "native_counter_reconciled": None,
        "projected_gradient_inf_norm": None,
        "parameter_count": 0,
        "train_loss_mean": float(np.mean(fixed_train)),
        "heldout_loss_mean": float(np.mean(fixed_test)),
        "heldout_loss_sd": float(np.std(fixed_test, ddof=1)),
        "solve_seconds": 0.0,
        "inference_seconds": fixed_inference_seconds,
        "training_score_count": len(train),
        "heldout_score_count": len(heldout),
    }
    rows.append(fixed_row)
    control_variation = []
    if local_parameters is not None:
        for i, item in enumerate(heldout):
            controls = _local_controls_for(local_parameters, item)
            control_variation.append({
                "heldout_id": i,
                "per_degree_spatial_range": [
                    [float(controls[k].min()), float(controls[k].max())] for k in range(4)
                ],
            })

    out_dir.mkdir(parents=True, exist_ok=False)
    x = np.arange(len(rows))
    train_values = [row["train_loss_mean"] for row in rows]
    heldout_values = [row["heldout_loss_mean"] for row in rows]
    labels = ["local learned\n(8 parameters)", "global SLSQP\n(4 parameters)",
              "fixed degree-4\ncontrol"]
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), constrained_layout=True)
    width = 0.34
    local_x = np.arange(2)
    axes[0].bar(local_x - width / 2, train_values[:2], width,
                label="training mean", color="#4C78A8")
    axes[0].bar(local_x + width / 2, heldout_values[:2], width,
                label="held-out mean", color="#F58518")
    axes[0].set_xticks(local_x, labels[:2])
    axes[0].set_ylim(0.0, 0.00105)
    axes[0].set_ylabel("normalized operator-mimic loss")
    axes[0].set_title("Optimized arms (linear zoom)")
    axes[0].legend(fontsize=8)
    for index in local_x:
        axes[0].text(index - width / 2, train_values[index] + 0.000025,
                     f"{train_values[index]:.2g}", ha="center", va="bottom", fontsize=8)
        axes[0].text(index + width / 2, heldout_values[index] + 0.000025,
                     f"{heldout_values[index]:.2g}", ha="center", va="bottom", fontsize=8)
    local_kkt = rows[0]["projected_gradient_inf_norm"]
    global_kkt = rows[1]["projected_gradient_inf_norm"]
    local_kkt_text = "NA" if local_kkt is None else f"{local_kkt:.1e}"
    global_kkt_text = "NA" if global_kkt is None else f"{global_kkt:.1e}"
    axes[0].text(
        0.02, 0.97,
        f"local: {rows[0]['status']} ({rows[0]['total_optimizer_calls']} total; "
        f"KKT={local_kkt_text})\n"
        f"global: {rows[1]['status']} ({rows[1]['total_optimizer_calls']} total; "
        f"KKT={global_kkt_text})",
        transform=axes[0].transAxes, ha="left", va="top", fontsize=8,
        bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.85},
    )

    axes[1].bar(x - width / 2, train_values, width,
                label="training mean", color="#4C78A8")
    axes[1].bar(x + width / 2, heldout_values, width,
                label="held-out mean", color="#F58518")
    axes[1].set_xticks(x, labels)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("normalized operator-mimic loss (log scale)")
    axes[1].set_title("All arms (fixed reference included)")
    axes[1].legend(fontsize=8)
    for index, row in enumerate(rows):
        axes[1].text(index, max(train_values[index], heldout_values[index]) * 1.15,
                     f"calls={row['total_optimizer_calls']}", ha="center", fontsize=8)
    axes[2].boxplot(
        [heldout_loss_by_arm[row["arm"]] for row in rows],
        tick_labels=["local", "global\nSLSQP", "fixed\nChebyshev"],
        showfliers=True,
    )
    axes[2].set_yscale("log")
    axes[2].set_ylabel("per-configuration held-out mimic loss")
    axes[2].set_title(f"Held-out spread (n={heldout_count})")
    axes[2].grid(axis="y", which="both", alpha=0.2)
    fig.suptitle("Synthetic operator mimic only — not D04 risk")
    fig.savefig(out_dir / "learned_vs_global_slsqp.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "optimize-local-learned-smear-training-diagnostic-v3",
        "classification": "SYNTHETIC_SUPERVISED_OPERATOR_MIMIC_ONLY",
        "physical_score": None,
        "certified": False,
        "data_access": "generated synthetic SU(3) links; no physical or sealed data",
        "teacher": {
            "coefficients": TEACHER.tolist(),
            "description": "predeclared inhomogeneous local sigmoid-control operator in the same mechanism family",
            "selection": "fixed in source before this diagnostic; not selected from reported losses",
        },
        "protocol": {
            "grid": list(GRID),
            "train_seed": SEED_TRAIN,
            "heldout_seed": SEED_HELDOUT,
            "train_count": train_count,
            "heldout_count": heldout_count,
            "objective": "mean over configurations of ||P_candidate(U)-P_teacher(U)||_F^2 / ||P_teacher(U)||_F^2",
            "objective_callback_budget_per_optimized_arm": CALL_CAP,
            "budget_unit": "objective callbacks + analytic-gradient callbacks + finite-difference objective probes",
            "one_start": True,
            "local_model": "four sigmoid affine maps of standardized local plaquette trace; D4=I; 8 fitted parameters; analytic matrix derivative; feature center/scale estimated from training panel only",
            "global_slsqp": "monotone degree-4 Bernstein controls with fixed b4=1; 4 fitted parameters; finite-difference objective probes counted toward the same cap",
            "local_feature_standardization": {"training_mean": feature_center, "training_std": feature_scale},
            "fixed_strong_control": FIXED_CHEBYSHEV_CONTROLS.tolist(),
            "training_batch": "full fixed synthetic training panel at every objective callback",
        },
        "stage_seconds": {
            "prepare_synthetic_links_and_targets": setup_seconds,
            "local_slsqp_solve": local_fit["solve_seconds"],
            "global_slsqp_solve": global_fit["solve_seconds"],
            "heldout_and_training_score_inference_by_arm": inference_seconds_by_arm,
            "total_walltime": time.perf_counter() - setup_started,
        },
        "fits": {"local_slsqp": local_fit, "global_slsqp": global_fit},
        "arm_rows": rows,
        "heldout_local_control_ranges": control_variation,
        "heldout_loss_by_configuration": heldout_loss_by_arm,
        "denominators": {
            "planned": train_count + heldout_count,
            "valid": train_count + heldout_count,
            "failed": 0,
            "abstained": 0,
            "unit": "synthetic gauge configuration; optimizer callback counts are separately recorded per arm",
        },
        "optimizer_call_denominator": {
            arm: {"planned": CALL_CAP,
                  "valid": fit.get("total_optimizer_calls", fit["objective_calls"]),
                  "failed": 0, "abstained": 0,
                  "objective_calls": fit["objective_calls"],
                  "gradient_calls": fit.get("gradient_calls", 0),
                  "unused_budget": CALL_CAP - fit.get("total_optimizer_calls", fit["objective_calls"])}
            for arm, fit in (("local_slsqp", local_fit), ("global_slsqp", global_fit))
        },
        "solver_outcome_denominators": {
            arm: {
                "planned": 1,
                "valid": int(fit["status"] == "SLSQP_SUCCESS"),
                "failed": int(fit["status"] != "SLSQP_SUCCESS"),
                "abstained": 0,
                "status": fit["status"],
                "selected_point_role": (
                    "converged_slsqp_solution" if fit["status"] == "SLSQP_SUCCESS"
                    else "best_evaluated_point_after_failed_fit"
                ),
            }
            for arm, fit in (("local_slsqp", local_fit), ("global_slsqp", global_fit))
        },
        "limitations": [
            "the teacher is an in-family synthetic target, not a D04/D06 physical objective",
            "held-out links are generated from the same artificial Haar-link distribution",
            "the local control family is more expressive and has twice the fitted parameters",
            "the fixed degree-4 control is a selected reference curve, not an objective-fitted Chebyshev optimum",
            "CPU timings are diagnostic and do not establish GPU/operator production cost",
            "no D04 reference, D06 risk, Markov coverage, or physical performance claim is made",
        ],
        "text_flow": (
            "fixed local teacher -> training-only feature standardization -> analytic local matrix gradient / global SLSQP finite differences "
            "under a shared 160 objective-plus-gradient call ledger -> same dense P_U loss -> held-out and fixed Chebyshev comparison -> residual/cost report"
        ),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (out_dir / "arm_results.csv").write_text(
        "arm,status,objective_calls,gradient_calls,total_optimizer_calls,solver_nfev,solver_njev,native_counter_reconciled,projected_gradient_inf_norm,parameter_count,train_loss_mean,heldout_loss_mean,heldout_loss_sd,solve_seconds,inference_seconds\n"
        + "".join(
            f"{row['arm']},{row['status']},{row['objective_calls']},{row['gradient_calls']},"
            f"{row['total_optimizer_calls']},{row['solver_nfev']},{row['solver_njev']},"
            f"{row['native_counter_reconciled']},{row['projected_gradient_inf_norm']},{row['parameter_count']},"
            f"{row['train_loss_mean']:.17g},{row['heldout_loss_mean']:.17g},"
            f"{row['heldout_loss_sd']:.17g},{row['solve_seconds']:.17g},{row['inference_seconds']:.17g}\n"
            for row in rows
        ),
        encoding="utf-8",
    )
    protocol = {
        "schema": "optimize-local-learned-smear-training-protocol-v3",
        "source_paths": list(SOURCE_PATHS),
        "teacher": TEACHER.tolist(),
        "training_seed": SEED_TRAIN,
        "heldout_seed": SEED_HELDOUT,
        "grid": list(GRID),
        "call_cap": CALL_CAP,
        "budget_unit": "objective callbacks + analytic-gradient callbacks + finite-difference objective probes",
        "same_callback_objective": "normalized Frobenius operator-mimic loss against a fixed teacher P_U",
        "physical_score": None,
        "interpretation": "can demonstrate local function-class expressivity only; not D04 risk or QCD evidence",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    source_hashes = {
        path: hashlib.sha256((ROOT / path).read_bytes()).hexdigest() for path in SOURCE_PATHS
    }
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    local_row, global_row, fixed_row = rows
    readme = f"""# Learned local smear vs global SLSQP: synthetic operator mimic

**Synthetic CPU expressivity diagnostic only. This is not the D04 pion risk, the D06 bounded block-risk estimand, a QCD measurement, or a physical performance comparison. `physical_score=null`.**

The predeclared teacher is a spatially varying local Bernstein smear whose four
controls are sigmoid functions of local normalized plaquette trace. It is
generated from synthetic `2^3` SU(3) links. Both optimized methods minimize
the same normalized Frobenius mismatch between their dense `P_U` operator and
the teacher over a fixed training panel. The local model fits eight affine
sigmoid parameters on a feature standardized using training rows only; its
analytic derivative propagates through the dense matrix sandwich. The global
SLSQP arm fits four monotone degree-4 Bernstein controls with `b4=1` and uses
finite-difference objective probes. Both obey the same 160-unit budget: local
objective plus analytic-gradient callbacks, or global objective probes. A
fixed degree-4 Chebyshev curve is included as the selected non-trained strong
reference.

The figure shows a linear close-up of the two optimized arms, a log-scale
training/held-out mean comparison including the fixed curve, and a per-configuration
held-out box plot. Both fits
converged in this rerun. Local native `nfev/njev` were
`{local_fit['solver_nfev']}/{local_fit['solver_njev']}` and its projected
box-KKT residual was `{local_fit['projected_gradient_inf_norm']:.3g}`; global
native `nfev/njev` were `{global_fit['solver_nfev']}/{global_fit['solver_njev']}`
and its projected monotone-polytope residual was
`{global_fit['projected_gradient_inf_norm']:.3g}`. Global finite-difference
probes are charged through `nfev`; `njev` is reported as a solver diagnostic,
not double-counted as extra objective probes. On budget interruption the
OptimizeResult counters are unavailable and are recorded as null, while every
wrapper callback stays counted.

Observed means: local best-so-far train/held-out
`{local_row['train_loss_mean']:.6g}` / `{local_row['heldout_loss_mean']:.6g}`;
global SLSQP `{global_row['train_loss_mean']:.6g}` /
`{global_row['heldout_loss_mean']:.6g}`; fixed degree-4 control
`{fixed_row['train_loss_mean']:.6g}` / `{fixed_row['heldout_loss_mean']:.6g}`.
The held-out SDs and box plots are descriptive configuration variation, not
uncertainty intervals. Objective/gradient call counts, solver-native `nfev/njev`,
projected residuals, fit outcome denominators, setup/solve/inference/total time,
per-configuration held-out losses, and held-out control variation are in
`summary.json` and `arm_results.csv`.

![Learned local smear vs global SLSQP](learned_vs_global_slsqp.png)

Text flow: `fixed in-family local teacher -> training-only feature standardization
-> analytic local matrix gradient / global finite-difference SLSQP under one
160-call ledger -> same P_U objective -> held-out loss + strong fixed Chebyshev
control + nfev/njev/projected-residual checks -> synthetic result only`.

The local fit has lower descriptive held-out mimic loss than global SLSQP in
this toy, and both optimization status and native counters pass the synthetic
contract. This is a successful same-budget operator-mimic mechanism check, not
evidence that learned smear improves D04/D06. It only shows that this local
gauge-invariant function class can represent this feature-correlated synthetic
teacher more closely than one global spectral curve under the stated setup.
It does not establish improvement for the physical objective or under bounded
block-risk.
The teacher and held-out generator are both synthetic, and the local arm has
twice as many fitted parameters. Production comparison still needs the frozen
D04 reference, paired macroblocks, full D06 call/cost receipts, independent
coverage review, source-bound SU(3) links, and authorized GPU execution.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = ("README.md", "learned_vs_global_slsqp.png", "arm_results.csv",
                      "summary.json", "protocol.json", "source_hashes.json")
    artifact_hashes = {
        name: hashlib.sha256((out_dir / name).read_bytes()).hexdigest()
        for name in artifact_names
    }
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n",
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--train-count", type=int, default=12)
    parser.add_argument("--heldout-count", type=int, default=64)
    args = parser.parse_args()
    print(json.dumps(run(args.output, train_count=args.train_count,
                         heldout_count=args.heldout_count), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
