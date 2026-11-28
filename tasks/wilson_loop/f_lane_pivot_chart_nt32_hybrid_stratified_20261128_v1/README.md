# Wilson F-lane stratified phase-chart boundary screen

**结论边界：**这是新生成的 open synthetic CPU 数值诊断，不是物理覆盖率、生产污染界或力的不确定度认证。所有拟合计划数、成功、失败、弃权和达到 `max_nfev` 的次数均按原始分母保留。

![分层完成率、Nt=32 初始化 overlap 与 solver cost](hybrid_stratified_comparison.png)

## 冻结的生成方案与计算流程

文字流程：`协议/门限先落盘 -> 3 个 overlap 真值 × 2 个 excited-state spacing × 4 个配对 fresh seeds -> 每 panel 96 个 AR(1) blocks -> raw matrices/manifest/lane contract 哈希捕获 -> 每个 R 单独做 Nt=32 三静态态初始化 -> fixed op0 / global pivot / hybrid 三 chart × 同三起点 -> 216 个全有限 Nt 拟合 -> 保存每一行状态、代价、条件数与点误差 -> 完整分母汇总和图`。

目标 transition 为 `R=2, m=0, n=2, operator=0`。其真值 `|Z0|` 分别为 `0`、`e^-13=2.26033e-06`（低于固定 chart 下界 `e^-12=6.14421e-06`）及 `e^-11=1.67017e-05`（高于下界）。同一 transition 的 operator 1/2 overlap 保持原 toy 非零值，作为独立的相位参照。能隙对照为原 toy 的 `E2-E1=0.350` 与压缩到 `0.12`；只调整目标 R 的激发态，基态能量和目标基态力差保持不变。

每个种子 ID `202611281701…202611281704` 在六个 stratum 中复用标准化随机 innovations，因此比较是配对模拟；不同 strata 不是独立重复。每 panel 内有序 blocks 使用 AR(1) `rho=0.5`，每个矩阵的相对噪声为 `0.003`，拟合沿用既有 regularized mean-covariance 目标、三组 starts、TRF analytic chart Jacobian、`max_nfev=2000` 和成功/有限值/秩 `67/67` 判据。由于 DGP 有 AR(1) 相关，协方差估计的有限样本解释不作 iid 声明；这里只比较同一面板的 chart 数值完成情况。

## 逐分层结果

| Stratum | Chart | Planned | Valid | Failed | Abstained | Max-nfev failure | Median solver evals | Median valid condition | Median valid force point error |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| exact_zero__nominal_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 265.5 | 97069 | 0.00034859 |
| exact_zero__nominal_spacing | largest pivot | 12 | 12 | 0 | 0 | 0 | 133 | 82988 | 0.00051301 |
| exact_zero__nominal_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 265.5 | 97069 | 0.00034859 |
| exact_zero__compressed_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 520.5 | 1.9493e+05 | 0.00035883 |
| exact_zero__compressed_spacing | largest pivot | 12 | 9 | 3 | 0 | 3 | 159.5 | 1.191e+05 | 0.00035883 |
| exact_zero__compressed_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 520.5 | 1.9493e+05 | 0.00035883 |
| below_fixed_bound_e_minus_13__nominal_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 256.5 | 97067 | 0.00034859 |
| below_fixed_bound_e_minus_13__nominal_spacing | largest pivot | 12 | 12 | 0 | 0 | 0 | 135 | 82988 | 0.00051301 |
| below_fixed_bound_e_minus_13__nominal_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 256.5 | 97067 | 0.00034859 |
| below_fixed_bound_e_minus_13__compressed_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 540.5 | 1.9492e+05 | 0.00035882 |
| below_fixed_bound_e_minus_13__compressed_spacing | largest pivot | 12 | 9 | 3 | 0 | 3 | 154 | 1.191e+05 | 0.00035883 |
| below_fixed_bound_e_minus_13__compressed_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 540.5 | 1.9492e+05 | 0.00035882 |
| above_fixed_bound_e_minus_11__nominal_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 249.5 | 97069 | 0.00034858 |
| above_fixed_bound_e_minus_11__nominal_spacing | largest pivot | 12 | 12 | 0 | 0 | 0 | 132.5 | 82992 | 0.00051301 |
| above_fixed_bound_e_minus_11__nominal_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 249.5 | 97069 | 0.00034858 |
| above_fixed_bound_e_minus_11__compressed_spacing | fixed op0 | 12 | 9 | 3 | 0 | 3 | 548 | 1.9494e+05 | 0.00035882 |
| above_fixed_bound_e_minus_11__compressed_spacing | largest pivot | 12 | 9 | 3 | 0 | 3 | 158 | 1.191e+05 | 0.00035882 |
| above_fixed_bound_e_minus_11__compressed_spacing | hybrid | 12 | 9 | 3 | 0 | 3 | 548 | 1.9494e+05 | 0.00035882 |

**预先写定的筛查门：STOP_HYBRID_PROMOTION_KEEP_AS_CONDITIONAL_FALLBACK。** Hybrid 需在每个分层都不低于 global pivot 的有效完成数、max-nfev 失败数不更多、median 总求解评估数不高 20% 以上，并且有效拟合的 median 绝对点误差不更大，才值得推进到一套独立 open calibration 设计。该门仅决定是否再做方法学试验；四个配对 seeds 不足以支持图表总体排序。误差列使用生成器真值作描述性诊断，不是标准误或显著性检验。

## 解释与限制

首先检查 `panel_summary.csv` 中初始化器实际估出的 `|Z0|`：truth 在 `e^-12` 一侧并不保证有限噪声初始化也落在相同一侧。`fit_results.csv` 保留每个计划的 chart × panel × start，不能只比较成功子集。每 panel 的原始矩阵、manifest 和 lane contract 存于 `source_package/`，并由 `artifact_hashes.json` 验证。

即便 hybrid 筛查门通过，也只表示可设计独立 open calibration；不会升级为 primary physical estimator。此 toy 不给 production overlap-floor、独立块/链来源、有限温或混合污染上界、正力 reference、C-lane 有限-T Creutz 推断、F-lane 基态力物理不确定度、review 或授权证明。Wilson C/F 继续分轨：`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed；未读取生产数据、未用 GPU/QUDA。
