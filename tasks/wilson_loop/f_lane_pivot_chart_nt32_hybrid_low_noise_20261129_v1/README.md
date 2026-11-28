# Wilson low-noise phase-chart activation screen

**结论边界：**这是新 seed 的 synthetic CPU 初始化器/条件可行性诊断，不是物理覆盖校准或力的不确定度。协议先声明对全部 fixed-op0 越界起点做配对拟合，不因结果选择 panel/start。

![低噪声初始化器、chart activation 与初始化完成情况](low_noise_activation.png)

文字流程：`预冻结 6 个 overlap×spacing 格、4 个 fresh seeds、noise=0.0003 -> 24 个 raw panels/hash captures -> 48 个 matched-Nt32 per-R initializer fits -> 72 个 planned chart starts -> 只在 initializer 有效的起点判定 fixed/global-pivot/hybrid bounds -> 对所有 fixed-op0 越界起点统一运行三 chart 配对 fit -> 保留成功/失败/弃权和图`。

目标 overlap、spacing、三组 starts、协方差、TRF/Jacobian、`max_nfev=2000`、rank 67/67 validity 规则和 trigger rule 与 [`f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1`](../f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md) 相同；唯一 DGP 改动是 relative matrix noise 从 `0.003` 降为 `0.0003`，seed 换为 `202611291701–202611291704`。每个 seed 在六格复用标准化 innovations；panel 内 AR(1) `rho=0.5`。fixed chart 边界为 `|Z0|>=e^-12=6.14421e-06`。

初始化器分母 `21/24` 有效。72 个 planned starts 中 `63` 个可评估，`9` 个因对应 panel 的 initializer 失败而不可评估；fixed-op0 越界 `0/63` 个可评估起点、global pivot 越界 `0`、hybrid 替代 pivot `0`、hybrid 越界 `0`。所有 planned/evaluable/unevaluable 状态保存在 `panel_summary.csv` 和 `start_activation.csv`。

显式状态表（N/E = not evaluable）：

| Decision | In-bounds / selected chart | Out-of-bounds | Not evaluable |
|---|---:|---:|---:|
| fixed op0 | 63 | 0 | 9 |
| global pivot | 63 | 0 | 9 |
| hybrid: op0 / alternate pivot | 63 / 0 | 0 | 9 |
| Conditional fit rule | not triggered `63` | triggered `0` | 9 |

成功 initializer 的 target `|Z0|` 为 `0.000865907–0.00814706`，即 fixed chart 下界的 `141–1.33e+03` 倍。即便真值设为界下的 `e^-13`，拟合坐标仍明显高于 `e^-12`；这说明本 DGP 的低噪声与当前 initializer 仍未触发 hybrid 分支，不说明生产数据不会触发。

三项 initializer 失败都在压缩谱隙 `E2-E1=0.12` 和 seed `202611291703` 的 `R=2` 拟合；各自达到 initializer `nfev=1000` 上限，rank 仍为 `18/18`，同面板 `R=3` 拟合有效。它们造成 9 个 chart starts 不可评估，不能把这些行算成“未越界”。详细 optimizer message 保存在 `initializer_results.csv` 与 `summary.json`。

## 规则触发的条件配对拟合

预先规则触发 `0` 行，按 chart 计数如下；若为零即停止，不额外挑起点或扩 seed。

| Chart | Planned | Valid | Failed | Abstained | Max-nfev failures | Median solver evals | Median valid toy-force point error |
|---|---:|---:|---:|---:|---:|---:|---:|
| fixed op0 | 0 | 0 | 0 | 0 | 0 | n/a | n/a |
| largest pivot | 0 | 0 | 0 | 0 | 0 | n/a | n/a |
| hybrid | 0 | 0 | 0 | 0 | 0 | n/a | n/a |

Predeclared method decision: **NO_TRIGGER_STOP_CHART_BRANCH**. Conditional fit rows are selected only by the fixed-chart out-of-bounds trigger; they are not an unconditional chart ranking or independent coverage sample. Toy-force point errors are descriptive. See `conditional_fit_results.csv` for all attempts and `source_package/` for hash-captured panels.

The first report-finalization attempt stopped after retaining all panels, initializers and activation rows because a failed initializer had a null hybrid-pivot count. `execution_recovery.json` records that serialization error and confirms the report, figure and manifests were rebuilt from retained rows without rerunning any panel, initializer or fit. Source and artifact manifests cover the code, report and captured inputs.

A zero-trigger result only means this low-noise DGP plus current initializer did not produce the trigger; it does not show hybrid unnecessary on production data. If hybrid does trigger but loses to global pivot or materially increases cost, retain only as a numerical fallback. Do not add more seeds to this same protocol after observing outcomes. Production overlap-floor, independent block/gamma-ps/initial-TV evidence, finite-T thermal/mixed contamination, positive force reference, independent review and authorization remain open. No production/sealed data, GPU or QUDA was used; Wilson C/F remain `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.
