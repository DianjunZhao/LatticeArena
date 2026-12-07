# Pion projection: bounded block-risk calibration handoff

## 当前状态与验收合同（2026-12-07，唯一有效）

物理状态为 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

2026-12-07 直接核读 [JLDG 官方 ensemble/configuration 索引](https://www.jldg.org/ildg-data/index.html)：页面列出 7 组数据，描述的 ensemble/action 不提供目标 quenched SU(3) Wilson-plaquette `β=6.0, 16^3×16` 原始源；页面说明配置通过 ILDG/JLDG VO 服务获取。此项仅是该索引范围内的 metadata 筛查，不代表其他 archive 全局无数据。文字流：`JLDG listed ensembles -> target action/geometry/valence channel absent -> no raw PP/A4P bytes or ordered IDs -> E/reference/anchor remain NOT_COMPUTED`。现有 CPU 结果已给出下面的条件判据。当前 checkout 的 preflight 只找到开发归档与合成摘要；2026-12-04 另核查了协议指定的 `/data/jinchen/ensembles/S16T16`，本地和 Kunshan 该精确路径均不存在；2026-12-06 又在 Kunshan 对同一父目录做 `maxdepth=2` 的 `S16T16*` 目录名筛选，未命中。筛选只覆盖该父目录两层内的名字，不证明其他位置或公开归档中全局不存在匹配输入；本轮未打开原始或 sealed 内容。未取得授权的原始数据包或所需证明时，在首个缺口记下来源、缺少的字段及 `ABSTAIN` 原因即可结束本次 intake；不必继续扩展同族合成面板。下方按日期保留的计划值与测试数是历史记录。

### 2026-12-06 E 源数组的精确数值 widening

`production_source_reader.py::_read_e_rows` 现在只接受有限 float16/32/64 的 PP/A4P 数组，再转为 binary64；拒绝更宽 dtype，避免静默舍入或溢出改变拟合输入。现有 production-intake 的 float64 正路径通过。新增的宽精度拒收用例在本机跳过：此处 NumPy `longdouble` 没有额外有效位，不能构造 float128 反例。该修改只闭合 reader 的类型/转换合同，不提供原始 E/reference、链覆盖或目标桥接证据。

### 2026-12-06 D-development 归档资格复核

复核 `d_development_reference_archive_20261125_v1` 的 README 与 source manifest：它保存的是 100 个 D-development 构型的派生拟合报告、图、源码快照及 hash，不包含 raw correlator arrays 或 bootstrap fit arrays；报告明确将 single-state reference gate 判失败，two-state 结果仍是同一 D 链上的探索拟合。该归档不能提供 E/reference 与 anchor 所需的共同 PP/A4P 原始切片，也没有 E 链 lineage、updater/初态/coverage 收据。因此它可保留作开发诊断，但不得进入 anchor 或 score 分母。文字流：`D-development summary/source hashes -> no raw PP/A4P bytes -> no same-root E reference/anchor -> no chain-TV/coverage replay -> keep NOT_COMPUTED/NOT_READY`。下一步仍是拿到开放的 E producer package 或精确公开 raw-source 入口；不再从这些派生结果反推生产证书。

### 2026-12-07 TIFR 公开目录交叉核对

再核对 [TIFR quenched 页面](https://theory.tifr.res.in/~sgupta/ilgti/physics/0flav.php) 与其[可申请配置目录](https://theory.tifr.res.in/~sgupta/ilgti/physics/configs.php)：前者给纯规范热临界耦合表，列出的 $N_t=16$ 项是 $24^3$、$\beta=6.45$ 的 metadata；后者可见配置表仅列 $N_f=2,N_t=4$ 的 staggered ensembles，并声明配置可申请。两个页面都没有本任务 $\beta=6.0,16^3\times16$ quenched Wilson 输入、$\kappa=0.14$ valence PP/A4P 原数组、ordered IDs 或 E-chain receipts。没有联系数据持有人，也不据此推断未公开集合不存在。文字流：`TIFR public metadata/request list -> no matching Wilson S16T16 valence package -> no common PP/A4P bytes or chain receipt -> E/reference/anchor stay NOT_COMPUTED`。

### 2026-12-06 Astra 理论边界与最小 intake

统计规则与目标桥接选项已冻结；不能由 agent 自行补造的是实际 E/reference、两条链的生成律和 target proof。接手者只需接收并审查一个获准开放包，并输出一张文本表：`source root | role | ordered IDs | byte/source hash | theorem/coverage | planned/valid/failed/unresolved/abstained | reviewer | first missing item`。

1. **E/reference/anchor 同源：**由 owner 事前 pin `RunSpec`、E-root 和独立发布的 reference SHA；reference 与 anchor 必须引用同一组 PP/A4P 原数组字节、行序、configuration/trajectory IDs、单位、fold、通道及拟合协方差规则。仅 `fit output`、相同路径名或重算出的摘要不够。
2. **链依赖与初态：**当前合同已冻结实际执行路径为 `markov_pseudo_gap_bernstein`（见[选定协议](bounded_block_risk_contract_v1.json)）：anchor 与 score 分别按各自计划单位热化 8 步，要求 $\gamma_{ps}\ge.20$、post-burn-in path-TV $\le.001$；score 计划 4,000 个 length-5 blocks，anchor 计划 4,000 个状态单位。不要再要求研究者重选依赖方法。anchor 和 score 各自绑定 lineage、实际 updater、初始律、burn-in/采样时钟、计划 block IDs、定理前提、平稳尾界及初态 TV。仅 ID 间距、经验自相关或 ESS 不构成覆盖收据。重算后 score 失覆盖支出合计须 `≤.04`，anchor 与目标桥接支出合计须 `≤.01`；不要求二者独立。TV 证明还须写明状态空间与编码：若有限精度 updater 的规范场律支持在有限编码点集，而目标是无原子的连续 Haar 规范场律，两者在原始 link 状态空间的 TV 为 1，不能据此声称小的初态 TV。应先对实际离散链给出统计覆盖，再以 source-bound 的 observable/estimator 偏差桥连接物理目标；若在共同编码路径空间证明初态 TV 为 $\delta_0$、每个可达共同历史上的条件转移 TV 为 $\epsilon_j$，则整轨 TV 至多 $1-(1-\delta_0)\prod_j(1-\epsilon_j)$，同一轨迹联合事件只支付一次。表中分列 `chain-law coverage | encoding/target-law bridge | initial/path TV | C/R or A* bridge`，不可把两类证明合并成一个未说明的 TV 数值。**当前 reader 对接范围：**`production_source_reader.py::_read_path` 仅接受 `pion-production-path-coverage-v1` 与 `v2-doeblin`，并要求 `path_tv_upper≤.001`、`gamma_ps_lower≥.2` 及冻结预算。独立-run 乘积律或 dependency-graph 定理虽是理论替代方案，当前入口不直接消费；若采用它们，须先有经过审阅的 reader adapter 映射及来源字节，不能把证明伪填为 Markov gap/TV 字段。
3. **目标桥接及共偏差：**direct `A*` 必须覆盖所有与有限-$T$ 数据相容的谱分支，包括任意弱重叠轻态；否则投影 miss 不能置零。surrogate 路在同一联合事件、同一 E-root 上对每个有符号分支 $d=s-m_*$ 外向形成 `[s_L-d_U,s_U-d_L]`，取全分支 hull，并另验 $C_U=\sup|s-m_*|\le .029$（$R=2.9$）。$C_U/R$ 是幅度门，不进入 alpha 账本，也不得再扣一次已进入目标集合的桥接误差。**reader 端点规则：**`production_source_reader.py::_inspect` 对每个理想 `acosh` signed branch 先外扩一次 `±SCALAR_MAP_ROUNDING_ABS_UPPER`，再形成 branch hull、计算 $C/R$ 并构造质量区间；验 `.029` 门时必须使用这些外向端点，不得按未扩区间通过，也不得把同一 rounding bridge 再扣第二次。

有限时间窗存在结构性不可识别性：可加入任意小正 overlap 的轻态，使所有已测时刻的相关矩阵变化任意小，同时改变最低能量。因此拟合一致、增加有限几个时间片或经验协方差都不能自行产生全谱遗漏态界或 $C_U$。**direct $A^*$ 路线不要求先排除这类态**：必须把所有与原始数据相容的弱重叠轻态保留在同一谱可行集合并投影到目标质量；若完整分支集合有来源支持、投影出的目标 hull 落在冻结域内，且后续六个端点 LCB 全部严格高于 `.05`，即可继续该路线。只有证明漏掉了可行分支、覆盖依据缺失，或最坏端点不能通过时才 `ABSTAIN`。surrogate 路线仍须逐分支证明向外舍入后的 $C_U\le.029$；有限时间拟合本身不构成排除或共偏差证明。不要用 synthetic panel 替代来源证明，也不新增测试代码。图文交付用上述表和流程 `immutable E bytes → reference/anchor alignment → path + initial-TV coverage → A* (retain every compatible branch) or signed C/R bridge → six LCBs → decision` 即可。

**含中点目标集的失败比例早停界。** 若本次目标质量 hull 与预测域的交集包含 $m_c=(0.1+3.0)/2=1.55$，在冻结预测域 `[0.1,3.0]`、$R=2.9$ 下，每个成功计划块在 $m_c$ 的归一化平方损失改进至多为 $1/4$，经认证失败的计划块按规则记 $-1$。设比较 $j$ 的完整 planned 分母中认证失败比例为 $f_j$，则
\[
\mathrm{mean}_j(m_c)\le \tfrac14(1-f_j)-f_j=\tfrac14-\tfrac54 f_j.
\]
现行 IUT 的半径、有限计划 TV 均值扣减和 anchor shift 对两个质量端点相同；分数对 $m$ 仿射，所以端点较小 LCB 不大于中点 LCB，进而不超过 $\tfrac14-\tfrac54 f_j-\Pi_j$，其中 $\Pi_j=r_{4000}+2N^{-1}\sum_i\delta_{ji}+b_j\ge0$ 按实际 receipt 重算。故在 $N=4000$ 时，任一比较若有至少 640 个**已认证**失败块（$f_j\ge.16$），即使取 $\Pi_j=0$ 也不可能严格越过 `.05`；可在六个端点 LCB 前直接报告数学早停。缺行或 unresolved 不是认证失败，仍按完整分母弃权，不能套用此界伪造失败比例。当前生产 $f_j$、$\Pi_j$ 均为 `NOT_COMPUTED`；该界只决定当次冻结规则是否可能放行，不是物理反证。文字流：`same-root planned IDs -> authenticated failure count / full denominator -> target hull contains 1.55? -> midpoint ceiling -> early ABSTAIN if ceiling <= .05, else run six endpoint LCBs`。

**初态 TV 的可复算充分条件。** 对同一离散编码状态空间上的真实转移核 \(P\) 与平稳律 \(\pi\)，若初态律 \(\nu\ll\pi\)，来源证明给出 \(W\ge\|d\nu/d\pi-1\|_{L^2(\pi)}\)，并对实际 \(k\)-step kernel 证明 \(\|P^k-\Pi\|_{2\to2}\le\rho_k<1\)，则按实际转移时钟热化 \(b\) 步可取
\[
\|\nu P^b-\pi\|_{TV}\le\tfrac12 W\rho_k^{\lfloor b/k\rfloor}.
\]
余下不足 \(k\) 步由 Markov operator 的 \(L^2\) contraction 不增该界；同一 kernel 下将初态映射为整条路径也不增加 TV。这里必须审 \(W,k,\rho_k,b\) 的单位和各自 source bytes；单独给 \(\gamma_{ps}\ge.20\) 不推出 \(TV\le.001\)，也不能把 8 个 length-5 score blocks 默认为 8 次 elementary update。若使用不同编码或连续 Haar 目标，需另给目标桥，不能套用该原始状态 TV 式。

### 2026-12-06 partial-map 坏态质量的有限样本上界

对预注册 total extension，坏态集合记为 $D_{bad}$，目标不变律下坏态概率为 $p=\pi(D_{bad})$。如果真实 updater 的 $m$ 步核有经独立审阅的全状态 minorization $P^m(x,\cdot)\ge\epsilon\nu(\cdot)$，则 $\sup_x\|P^{qm}(x,\cdot)-\pi\|_{TV}\le\delta_q=(1-\epsilon)^q$。在看结果前固定 $K$ 个观测点，首点距已记录初态至少 $qm$ 次实际转移，之后每对观测点也至少相隔 $qm$ 次实际转移；拒绝更新照计时。条件于此前所有观测，每个新点为坏态的概率至少 $(p-\delta_q)_+$，故零坏态概率至多 $[1-(p-\delta_q)_+]^K$。零坏态时单侧 $1-\alpha_{bad}$ 上界为 $p_U=\min\{1,\delta_q+1-\alpha_{bad}^{1/K}\}$；只要选中点出现坏态，这个简单零计数规则就取 $p_U=1$，不另作事后筛选。

为 partial-map extension 预留 $\alpha_{bad}=0.001$，并要求 $\delta_q\le0.001$。取 $q=\lceil\log(0.001)/\log(1-\epsilon)\rceil$（$\epsilon=1$ 时取 $q=1$），零坏态至少需要事前选定 $K=361$ 个观测点，才能使 $p_U=0.001+1-0.001^{1/361}=0.019953143\ldots\le0.02$；它们必须实际放得进冻结的 4,000-unit 计划。anchor、score 若来自不同链/目标律须分别出具证明；只有同一随机事件和同一目标律已被来源绑定，才可共用坏态界。窗口/路径定义的坏态使用相应路径核，不能把重叠窗口计成独立状态。$\alpha_{bad}$ 从既有目标/anchor bridge 的 $.01$ 总预算中支出，余下最多 $.009$ 留给其余 reference、anchor 和 conditional-bridge 覆盖，不能额外叠加预算。

若 conditional-good bridge 上界为 $b_U$，总共偏差按 $C_U^{ext}=\max\{b_U,(1-p_U)b_U+1.45p_U\}$ 计算并须通过 $.029$ 门；当 $b_U<.029$ 时，所需坏态质量条件为 $p_U\le(.029-b_U)/(1.45-b_U)$。因此 $p_U\le.02$ 只在 $b_U=0$ 的最好情形足够。诊断列出 $m,\epsilon,q,K$、真实 transition clock、坏态计数、$p_U$、$b_U$、共同 alpha、$C_U^{ext}$ 和 reviewer。该推导给出可执行的收件标准，不产生当前 updater 的 $\epsilon$、坏态观测或生产覆盖证据；若全状态 minorization/初态时钟无来源证明，仍写 NOT_COMPUTED 并由 direct $A^*$ 分支独立继续。

### 开放包的逐项核验记录（待 producer 提供）

| 外部收据 | 独立重算并记录 |
|---|---|
| E/reference/anchor | 从事前固定的 RunSpec 和独立发布的 reference SHA 起步，列出 reference 与 anchor 的 E 数组摘要、行数、首个 ID/切片差异及 fit output 摘要。两角色须逐行匹配同一不可变源，保留拟合所用通道、fold、单位和协方差规则。 |
| 链依赖及初态 | anchor 与 score 各列 actual updater、初态/热化时钟、采样单位、依赖定理前提、平稳路径失覆盖上界及初态 TV 上界。按实际定理重算两条路径的支出，再与 target projection 合账；任一实际链缺少可验证前提即保留该项为未决。 |
| 物理目标及共同偏差 | direct 路给出所有相容谱分支向 $m_*$ 的投影。surrogate 路在同一联合可行集上逐分支给出 $s-m_*$ 的有符号端点及其来源，取绝对值上确界 $C_U$，外向核验 $C_U/R\le .01$（$R=2.9$）。若该集合使用从 E 估计的协方差或权阵，证明其波动及正则化在集合中被同时覆盖，或给出固定权阵的来源与适用性。经验协方差本身无法推出共同偏差上界。 |

### 2026-12-05 理论合同核对与 intake 完成条件

**可执行的理论路线已冻结；没有待研究者再选的统计规则。** 在同一个 immutable E-root 中，reference 与 anchor 必须复用相同 PP/A4P 原始字节、行序和 configuration/trajectory IDs；reference claim、RunSpec、target proof 和 score table 分别回链该 root。score 与 anchor 的路径覆盖可用 union bound 合并：score miss 总额不超过 `.04`，目标/anchor 桥接 miss 总额不超过 `.01`，因此不需要额外假设二者独立。链依赖须由同一真实生成律支持，至少交付下列一种可审阅证明：实际 block-chain `gamma_ps` 下界及 post-burn-in 初态 TV；完整独立 run 的乘积律；或完整计划 block 的 dependency graph、着色及类内联合独立。ID 间距、样本自相关或经验 ESS 均不能替代这些证明。

**目标桥接的边界。** direct `A*` 只有在联合谱集合包含所有与数据相容的有限-$T$ 谱、特别是弱重叠轻态时，才能把谱投影步骤的额外 miss 置零；E 总体均值盒仍须支付其统计失覆盖概率。anchor 覆盖与 target/E 统计覆盖的失覆盖概率合计须不超过 `.01`，并与 score 的 `.04` 另列后满足总预算 `.05`。surrogate 路线须在同一 E-root、固定 PP scalar map 上外向重算代理量总体均值 $s$ 的覆盖盒 `[s_L,s_U]`（不是 $m_*$ 的均值盒），对每个有符号 $d=s-m_*$ 分支形成物理质量区间 `[s_L-d_U,s_U-d_L]`，再取全分支 hull。共同偏差幅度另定义为同一联合覆盖集上的 $C_U=\sup|s-m_*|$，并独立核验 $C_U/2.9\le .01$；这项幅度门不是失覆盖概率，不能与 alpha 相加或相互替代。已进入目标集合的 `C/R` 桥只计一次，不得再作为独立惩罚重复扣减，也不得把没有来源证明的 `C=0` 代入。

**下一位 agent 的唯一工作是接收并审计真实开放校准包。** 依次重算同源 E-root、链 lineage/initial-law/coverage、目标全谱或 signed-branch proof、全 `4,000×3` 计划 score table 与失败分母，输出文本流程 `source bytes → E/reference/anchor alignment → path and initial-TV coverage → A* or signed C/R bridge → six LCBs → decision`。首个缺项即保留完整 `planned/valid/failed/unresolved/abstained` 分母并 `ABSTAIN`；不要再生成同族 synthetic coverage 面板。该 intake reader 只能重放字节和算术，producer 身份、定理前提与独立审阅必须由各自真实来源支持。

### 2026-12-05 开放包的 reference 与投影证明交叉核对

- **同源 E 与 reference。** 上游独立固定的 reference SHA 现在对应 `reference_claim` JSON（`pion-reference-fit-inputs-v1`）。它绑定 `run_spec_sha256`、`e_correlators_sha256`、`reference_fit_sha256` 和 `fit_output_sha256`。前两者固定行序、通道和原始数据，第三项取冻结 protocol 的完整 `reference_fit` 对象的规范 JSON SHA-256（键排序、紧凑分隔符），最后一项对应同次捕获的非空 `reference_fit_output`。下游 E-root 再引用 claim，避免摘要循环。只有 fit output 的旧包无法回放这条反向来源链。
- **路径与覆盖。** 两条链仍按原有顺序、时钟、路径和边际 TV 规则重放；空的 updater、初始律或路径定理文件即使 SHA 和 receipt 自洽也弃权。Doeblin 参数与实际 updater 的对应关系仍须独立审阅。
- **目标与共同偏差。** direct 路的 `target_proof` 使用 `pion-direct-target-projection-proof-v1`，surrogate 路使用 `pion-surrogate-target-bridge-proof-v2`。两者绑定 E-root、target law、anchor coverage、同一事件、具名分支的规范 JSON SHA、非空 `target_math_proof` 和精确 projection miss。receipt 必须满足 $0\le p_{\rm proof}\le p_{\rm receipt}$ 且 $p_{\rm receipt}+p_{\rm anchor}\le0.01$。surrogate 在此基础上重算有符号分支、scalar 舍入外包及 $C_U/2.9\le0.01$。任意缺去原证明中的弱态分支或少计失覆盖预算会在计算 LCB 前弃权。
- **交接。** 当前没有经独立固定的生产 E/reference、两条真实路径和初始律证据、覆盖所有相容弱态的有限-$T$ 投影证明，或同一事件的总体 scalar 定义域与 signed C/R 证明。下次从 producer 获取这些开放材料及完整 score 表，再重放和独立审阅。若 producer 自始漏掉可行弱态，重算摘要也无法发现。生产状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 同一 E 包的结构验收入口

在获准的开放校准包上，将下表角色一次性传给 `capture_source_snapshot`。调用 [read_pion_production_snapshot](production_source_reader.py) 时传入事前留存的 `expected_run_spec_sha256`、发布的 `expected_e_root_sha256` 和上游 `expected_reference_sha256`。三者均与捕获字节复算。该入口返回 `STRUCTURALLY_REPLAYED_NOT_CERTIFIED` 或带首个拒绝原因的 `ABSTAIN_PION_PRODUCTION_INTAKE`。独立读取不修改 RunState。现有 [statistical gate](evidence_adapter.py) 的 source-byte 默认模式为 `production`：同一次 `source_root/source_paths_by_envelope` 捕获中，生产角色放在 anchor route，另传独立固定的 E-root 与 RunSpec SHA。此 gate 必须先通过上述 reader，再把两条链的实际登记摘要/依赖参数与 score、anchor envelopes 核对。生产模式不能通过 `require_source_bytes=false` 降级为 metadata-only；已有预捕获的单独 score/anchor 视图不证明同次捕获，它们仅用于显式 `source_byte_mode="legacy_diagnostic"` 重放。direct `A*` 与 surrogate C/R 两路现都接入同一 source-bound score-table reader 和固定物理目标下的 joint Markov IUT：score 表覆盖全部 `4,000×3` 计划格，并绑定 verified operator-stage digest、RunSpec、E-root、score map 和有序 block IDs；reducer 按各 comparison 的完整计划分母重算六个 target-endpoint LCB。surrogate 路从同一 E-root 的 `PP_n0` 行计算固定 folded-PP `m_eff(4)` 标量的 Markov 均值盒，再按每个 signed branch $d=s-m_*$ 形成 `[s_L-d_U,s_U-d_L]` 并取全分支 hull；`C/R` 已进入该目标区间，不再另扣 anchor score-shift。两路只需分别满足其边际覆盖并列入 `.01+.04` 并集账，不要求 anchor/score 独立。软件重放仍只到 conditional/draft，不能认证 producer 身份、目标集合完整性或统计假设。

| 捕获角色 | 可核对的内容 |
|---|---|
| `run_spec`、`e_root`、`reference_claim`、`reference_fit_output`、`e_correlators` | RunSpec 固定 E/score chain、target law、校准 split、ensemble、通道/fold、`pp_order`、`dimension_order=configuration,channel,time`、E 的 configuration/trajectory IDs 和 4000 个 score block IDs。E manifest 的 reference 与 anchor 均指向相同的整个 E 数组及全部行；可以直接按 ID 比较。仅接受 `optimize-d04-raw-correlators-v1` 的开放交换格式：NPZ 中有 schema、两个 ID 向量、实数 PP(configuration, PP_n0/n8/n16, t=0..15) 与 local A4P(configuration, t=0..15)。要求整数 ID 严格递增、两角色全行共用、数组有限且恰有 4000 个 E 单位。#5 不依赖 #6 的拟合代码；原始硬件布局、按角色取不同切片、不同来源或重排数组需另附映射，此 reader 不解释这些格式。 |
| 每个 `{anchor,score}_lineage`、`_updater`、`_initial_law`、`_coverage`、`_coverage_proof`；另有 `score_marginal_tv` | lineage 引用同一 E-root、chain、target law 与 updater 摘要。有序 block IDs 匹配计划，定步长 timeline 从登记的 burn-in 前时钟到首样本至少经过 8 个相应单位，anchor 逐状态对齐 E trajectories；score 每五个有序保存步组成一块。coverage 绑定该 lineage、初态和 theorem 文件，并重算每条完整路径声明的 stationary size 加 TV，anchor ≤.01、各 score 分量 ≤.04。另用已有 marginal TV reader 核对全体 score blocks 的单独 TV 输入；边际收据不会替代路径定理。 |
| `target_receipt`、`target_proof`、`target_math_proof`；surrogate 路线另含 `scalar_map`、`scalar_map_domain_receipt`、`scalar_map_domain_proof` | 同根与 anchor coverage 摘要相符，且覆盖说明绑定 target proof 的捕获字节。各分支端点为精确数值字符串，projection miss 加 anchor 路径覆盖成本 ≤.01。direct 路线输出所有物理质量分支和整体 hull，要求均在 [0.1,3]；surrogate 路线限于固定 `pion-folded-pp-cosh-effective-mass-t4-v1` map，reader 从同一 E-root 全部 `PP_n0` 行重算有界 scalar mean box，再对每个 `d=s-m_star` 分支形成物理质量区间并取 hull。它逐分支重算 $C/R$，要求声明不低报且 ≤.01；source map、scalar mean box、anchor lineage/TV 与 target/branch proof 一起写入 composite target-set digest。两路将同一 `4,000×3` score table 送入 IUT；任何缺行或未决 outcome 均按原分母弃权。 |

**诊断读法。** `预注册 RunSpec → 同一 E 字节全部行 → 两条有序路径及各自覆盖声明 → A* 投影，或 scalar mean box 减 signed C/R branches → source-bound score table → 六个 LCB / 0.05 门 → conditional draft 或 ABSTAIN`。两路现都能重算目标区间、读同一 score table、核对候选 digest 与完整计划分母，并运行 decision-only IUT。scalar fallback 不要求 score/anchor independence receipt：固定真目标下分别控制 score 事件与 target-set 事件，按 `.04+.01` 并集界，不依赖两者独立。anchor 均值区间仍须满足真实链的 Markov 定理及初始 TV；target proof 须覆盖全谱分支，二者的 miss 成本都计入 `.01`。当前包缺真实 correlators、可信发布的 E/reference/anchor、真实 chain/updater 与初态依据、可审阅的全谱和遗漏态覆盖，以及能认证失败事件与 reviewer 独立性的证据。reader 核对格式、字节引用和区间算术，不重新拟合 D04 E-reference、不重建谱、不从有限样本推导实际 gap/TV，也不认证 target proof 内容；恒定 stride 和 non-overlap 是本格式的适用条件。score 表中的 `authenticated_failure` 仍是待外部授权核实的结构标签。因此现有 LCB 只能是条件结果，`physical_score=null`。

**测试精简（2026-12-05）。** 删除仅按 PNG/CSV 字节数阈值判断图表和表格是否有效的断言；保留数值/分母语义检查、artifact SHA-256 与 source-root 绑定。当前 `tests/` 下不再有这类 `st_size`/`getsize` 断言。Optimize 中曾被提议删除的固定 132 次 callback 断言在当前 checkout 已不存在；Wilson 的单位、符号和空 kernel 输入拒绝仍是活动合同边界，不作为冗余清理。

**本轮测试清理复核。** Astra 对两个 PR checkout 的 tracked `test_*` 定义作 AST 重复检查，没有发现完全重复函数或同一作用域的重名遮蔽；因此本轮不删除仍覆盖不同拒绝路径、数值边界或物理反例的测试。之前已移除的报告字节阈值、固定路径/文案和过期 synthetic-only 用例仍按上文记录。

### 已选主方案与可复算阈值

- **来源与目标。** 参考拟合和 anchor 使用同一个 candidate-blind E 快照的同一批有序状态，预先冻结同一 ensemble 的独立 score run 及训练产物。E 的原始行键为 `(generation,chain,trajectory,channel,source,time)`，两角色保留相同的原数组引用、fold 和单位。用 PP(n=0,8,16) 偶折叠与 local A4P 奇折叠做协议的共享两态主拟合（$t=3,\ldots,8$），并保留窗口与三态检查。anchor 直接使用这些原始相关函数的**总体均值向量**。一个构型的有效质量和一个拟合得到的点质量均不充作该向量。[冻结参数](bounded_block_risk_contract_v1.json)
- **路径与初态。** 默认使用协议的 Markov 方案。score 单位为连续 5 个保存构型组成的块，计划 4000 块；anchor 使用其自身的 4000 个计划单位。两条链按各自单位 burn-in 8 步。逐条记录从初态到首个观测及所有后续观测的 updater/rejection 与 transition 数，把依赖界证明在实际观测的路径状态上。若源提供每 $k$ 个**对应单位**的全域 minorization 常数 $e$，则从任意初态可接受的充分条件为 $(1-e)^{\lfloor 8/k\rfloor}\le .001$。两链还各需实际观测核的 $\gamma_{ps}\ge .20$ 证据。参数为验收阈值，当前没有实测或证明值。
- **覆盖与共同偏差。** E 的 $d$ 个预冻结均值坐标共用一次路径转移，预算取 $.001$；带双侧尾的坐标界各侧按 $.009/(2d)$ 计算，并交付各坐标全域支持或适用尾定理。对覆盖域中所有相关函数和允许谱（含有限 $T$ 余项）反演 $m_*$；不能排除的弱重叠轻态也进入 $A^*$。在该直接目标路线，$A^*$ 已覆盖物理质量，额外的 scalar bridge 扣减为零；这没有给任何有效质量代理签发 $C=0$。如需使用下述原有 scalar 合同，预先固定标量映射，必须由同一联合事件证明 $\sup|\mathbb E[s]-m_*|\le .029$。score 在固定真目标下用每个分量 $.039$ 的单侧平稳尾和 $.001$ 路径转移，三项均通过才作一次 IUT 决定。以上分配以确有相应 TV、覆盖和谱证据为前提。诊断不产生这些证据。

**1. Producer 交付一个可复核的来源清单。** 同一个已认证 E run 足以同时提供 reference 和 anchor。一个 candidate-blind E-root 绑定两种角色的成员表、按序 state IDs、PP-even/A4P-odd 原数组字节摘要；同一数组复用时，两表引用同一摘要和对应行。列明 ensemble/generation/split、action、边界、单位、fold/sign、fit window、covariance/map 及运行版本。另记事前冻结的 RunSpec（比较、score map/support、训练筛选规则、计划 score IDs）；读取 score outcomes 后生成的 scored root 回链 E-root 与 RunSpec。可共用物理存储，需保留角色访问与冻结时间记录、成员交叠及共享随机量。经授权的 reader 重算摘要并核对来源责任方确认的预期 root 与角色；[immutable-binding wrapper](iut_adaptive_support_receipt.py) 只检查一致性。验收时先按 (generation, chain, trajectory) 连接两份角色清单、列出共享及独有状态；对共享状态按 observable 与源位置核对原数组切片及摘要。相同成员解析到不同原字节、无来源行号或 score 使用了冻结后重选的 anchor，均弃权。若采用跨来源 reference/anchor，须记录联合抽样律、target 对齐和误差预算。

**2. Producer 给出真实抽样律下的覆盖依据。** 对 anchor 特征和三组 score 分别说明目标总体、单位是状态或 block、初始律、burn-in、已保存状态间实际 transition 数、完整计划映射及所用定理。共享数据时，一份证明可按角色引用。选择与来源相符的一条路径即可。

| 真实生成方式 | 最小可验条件 |
|---|---|
| 单条 Markov 链 | 绑定实际 updater、平稳律与 scored block kernel，证明所用浓缩定理需要的参数界（如 block-chain pseudo-gap 的正下界），另给初始 TV 上界。举例，若实际 $K$ 保持 $\pi$ 且全域 $K^k(x,\cdot)\ge\epsilon\nu(\cdot)$，则 $\delta_b\le(1-\epsilon)^{\lfloor b/k\rfloor}\delta_0$；也可用实际 $k$ 步中心化 $L^2$ 收缩 $\beta<1$ 和初始密度距离 $M$ 得 $\delta_b\le M\beta^{\lfloor b/k\rfloor}/2$。两式只给 burn-in 界，尚须将浓缩定理映射到实际 score。 |
| 独立的完整运行 | 证明所用各 run 的初态和更新随机性形成乘积律，并处理共用的随机训练、参考或调参量。对有界的每个完整 run 均值按其计划块数加权作 [Hoeffding 界](independent_run_hoeffding.py)，run 内可任意相关。这直接覆盖该生成计划的均值；若主张平稳总体，另给初态/总体偏移界。 |
| 已证有限依赖 | 交付覆盖所有计划单位的依赖图、着色及生成律证明，使定理要求的无边集合联合独立，并给各分数的事前支持。样本自相关、ESS 或配置间隔不足以确定该图。 |

用平稳路径定理转移到实际初态时，若完整事件路径 TV 上界为 $d$，在相应的 anchor 或 score 预算内只为这次转移扣一次 $d$；扣除后定理所用尾概率须为正。若目标是实际有限计划均值而统计界以平稳均值为中心，还须在 LCB 中扣 $N^{-1}\sum_i\operatorname{osc}(Z_i)\delta_i$，其中 $\delta_i$ 是第 $i$ 个计划 block 的边际 TV。逐块边际不能充作任意联合事件的路径 TV。直接针对实际抽样律的定理按自身假设记账。

**有限依赖图的定量入口。** 对 $N$ 个 planned block 分数 $Z_i\in[a_i,b_i]$，若有来源绑定的 dependency graph，且每个 color class 的分数向量确为联合独立，给出其 fractional chromatic number 的上界 $\kappa\ge\chi^*$，则 Janson Theorem 2.1 给出一侧均值惩罚
\[
\epsilon_{graph}=\sqrt{\frac{\kappa\log(F/\alpha_S)}{2N^2}\sum_{i=1}^{N}(b_i-a_i)^2}.
\]
等宽 $w$ 时为 $w\sqrt{\kappa\log(F/\alpha_S)/(2N)}$；普通 proper coloring 的颜色数可作 $\chi^*$ 的保守上界。当前三比较 pointwise IUT 对每个分量分别以 $F=1,\alpha_S=.04$ 控制 marginal size，再与 $\alpha_A=.01$ 的目标集覆盖按并集界合并；只有要报告三项 simultaneous confidence bounds 时，才把 $F=3$（或等价 Bonferroni 分配）放入公式。失败 block 按预注册规则编码后仍在同一 planned 分母和 dependency graph 中。该入口不能由 trajectory spacing、经验相关或 ESS 推出 graph/颜色类独立性；图与着色的结构校验也不认证其物理生成律。[Janson (2004), Theorem 2.1](https://www2.math.uu.se/~svantejs/papers/sj150.pdf#page=3)

**3. 从 source-bound 覆盖集到物理目标。** 固定 $m_*=a_t m_{\pi,0}$、$D=[0.1,3.0]$、$R=2.9$。E 侧给 PP/A4P **联合**置信域 $B_E$，记录所用支持或尾界、链依赖、初始律及覆盖概率；用候选盲周期谱模型和已覆盖的遗漏态余项反演，保留所有与 $B_E$ 相容的基态质量构成 $A^*$。只有实际目标落在模型/余项类且全部随机失覆盖预算合计 $\alpha_A\le.01$ 时，才有 $P(m_*\in A^*)\ge.99$。集合为空、超出 $D$、模型余项无界或外包计算未闭合，均直接弃权。完整多分支可逐支取最坏界，或用包含所有分支且仍在 $D$ 内的区间 hull 配现有区间 reader。直接覆盖物理目标时，同一 bridge 已计入 $A^*$。

若只能交付 scalar surrogate $s$，在同一联合覆盖事件上提交 $C_U\ge\sup_{(s,m)\in J}|s-m|$；只有同时盒 $s\in[l,u]$, $m_*\in[L,U]$ 时可取 $C_U=\max(|u-L|,|U-l|)$。四矩途径还须提供实际 observable 的事前支持/尾界、四矩联合盒及谱余项。合同门为 **$C_U\le0.029$（质量单位），即 $C_U/R\le0.01$**。因冻结的两臂预测差至多 $R$，截断平方损失差对质量的 Lipschitz 常数至多 $2/R$。若以 scalar 点估计为中心、随机覆盖半径为 $r$，LCB 扣 $2(r+C_U)/R$；若随机半径或 bridge 已通过对集合取最坏界计入，分别只扣未计入部分。在同一事件中，对每个可行的 $(s,m)$ 和每项比较使用同一个目标偏移 $s-m$；$C_U$ 与 $R$ 均以 $a_t m$ 表示，$C_U/R$ 无量纲。分别拟合所得的三个边际偏差上限，须先证明共同覆盖或在 .01 内分配失覆盖概率。无独立于拟合点差的物理偏差依据，或质量门未过，scalar 路线弃权。

**交付判据。** 在每个固定真目标、每个成立的分量零假设下，score 检验在包含共享 reference/anchor 随机性的完整联合律上误拒概率须 $\le.04$；若用条件检验，其 size 界须在实际条件律下几乎处处成立。对所有 $m\in A^*$ 均通过三项检验才放行。因此只要有一个真零假设，联合误放行概率至多 $.01+.04=.05$，无需假设 $A^*$ 与 score 独立。这个证明只适用于“三项全部通过”的决定。每臂报告 $L_j=\inf_{m\in A^*}\mathrm{LCB}_j(m)$；[当前生产 reducer](bounded_block_risk_iut.py) 在冻结域内 clip 不激活，得分关于固定目标仿射，Markov 半径及误差扣减与目标无关，因此只需计算 $A^*$ 两端；当前调用使用双侧 support-gap 半径（family=1），该结果是 decision-only IUT，不是三项同时置信带。`bounded_block_risk_iut_adaptive_support.py` 是可选/历史原型，不是当前生产 adapter 调用路径。每臂同时列 planned/valid/failed/abstained、失败规则、coverage 来源和各项 α 开销。事前定义的失败块按合同记 $-1$；身份缺失或未计算的块不能据此补值。仅当三项 $L_j>0.05$ 且全部收据通过审阅，才满足此联合判据；该 reducer 自身只返回 conditional decision。

`核对 E 与 score 角色清单 → 选择实际抽样律的覆盖证明 → 反演完整 A* 或验证 C_U → 三项全计划最坏 LCB → 条件通过或报告首个弃权原因`

**待交付的最小诊断。** 输出一份文本表即可，每条收据绑定被审阅的 source root、生成版本及签发者。缺件行保留 reason 和受影响的比较。

| 收据 | 必须能从表中重建的量 | 当前可复用入口 |
|---|---|---|
| E 与 score | reference/anchor 两角色逐成员 ID 与原数组摘要、二者重叠、score 计划与实际 IDs 差集、失败事件及失败分母 | [绑定检查](iut_adaptive_support_receipt.py) |
| 依赖与初始律 | anchor 和各 score 的目标、生成轨迹→保存状态→计划块→分数的映射（含拒绝后重复状态及相邻块共用状态）、每步转移数、定理假设依据、路径 TV 与逐块边际 TV、事件 α 及有限计划均值扣减分别列账 | [逐块 TV 收据读取](per_block_tv_source_reader.py) |
| 目标桥接 | 联合域、已覆盖的遗漏态、各质量分支、域外/空集检查；scalar 分支另列最坏质量对、外向上界及 $C_U/R$，指明共偏差为何对所有比较同时成立 | [谱区间方法](anchor_spectral_interval.py) |
| 联合放行 | 画完整目标域上三项 LCB 与 0.05 门或列出严格最小值及其证书；列明每项支持、尾概率、失败和弃权分母 | [当前固定目标 decision-only IUT](bounded_block_risk_iut.py)；adaptive-support 文件不是生产 gate 的当前调用 |

**怎样判断目标桥是否具有辨识力。** 对有限的 PP-even / A4P-odd 时间窗，考虑在允许的谱模型中加入更轻的态 $m'$。若其两个端点矩阵元均按 $\sqrt{\epsilon}$ 缩小且其比值符合该模型约束，两个通道的新增项分别为 $O(\epsilon)[e^{-m't} \pm e^{-m'(16-t)}]$。在预测值位于联合盒内部时，两通道可同时留在原盒内，而谱底变为 $m'$。因此 producer 要报告在实际余项/重叠假设下仍可行的最轻质量，并将它纳入 $A^*$ 或 scalar 路线的 $C_U$；真实谱约束若排除此反例，列明排除它的输入与适用的质量范围。同一 E 字节和两通道拟合一致本身无法排除弱耦合轻态。

## 历史记录（仅供审计）

<details>
<summary>展开历次开发结果与已被顶部合同取代的开工指引</summary>

### 2026-11-28 方法默认值快照（由 2026-12-04 开工单覆盖）

`F=3`、bounded block-risk、score/anchor 错误预算和 Markov 覆盖路线已有明确方案及图文敏感度诊断；研究默认值已自选为 `a_t m_pi`、`R=2.9`、clip `[-1,1]`、`delta_star=0.4205`、效应门 `0.05`、score-chain `gamma_ps>=0.20`/burn-in `8`/`N=4000`/TV `<=0.001`、**anchor-chain Markov Bernstein `n_A=4000`、`gamma_A>=0.20`、burn-in `8`、TV `<=0.001`、`alpha_A=0.01`**，以及拟议 `C/R<=0.01`。选择 Markov anchor 为主路，是因为本任务的 HMC 配置不应在没有来源证明时假定为 IID；`n_A=1000` bounded-IID Hoeffding 只保留为确有 1000 个 IID stationary units 收据时的备选。候选 anchor scalar map `m_eff(4)` 有 snapshot CPU reader，但尚未独立审阅。2026-11-28 的精确无噪声反例证明：仅靠该标量和 `[0.1,3.0]` support，连正两态周期 PP 子模型都无法普遍保证 `C/R<=0.01`；在当前无 gap/overlap 限制的类上 minimax `C/R>=0.051724`。一个特定四时间向量虽能分开原反例对，但新的正多态构造又让不同 ground mass 的两组正谱在四时间特征上相撞，故“增加几个时间点”本身也不能认证全局可识别性。需另有可信的态数/gap/overlap 限制及确定性 target bridge，或直接提供可审计的 common-bias 界。通用 `core/evidence.py` schema v2 与 Pion task adapter 仍只核验 source bytes/元数据一致性，完整 statistical stage 最多到 `draft`，不认证 digest authority、reviewer 身份、统计独立性或物理有效性，也不计算物理 score。真实 score/anchor 链的 `gamma_ps`/TV、E-reference、可接受 map/common-bias `C` 收据仍缺。Pion 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`；按用户要求，E/gap/validation/shared holdout/confirmation 保持封存，不启动 GPU/QUDA。

### 2026-11-26 自选 anchor 覆盖主路：Markov-aware，不假定 IID

我将 anchor coverage 主路定为固定有界标量的 Markov pseudo-gap Bernstein：`n_A=4000` 链状态、`gamma_ps>=0.20`、8 个状态 burn-in 后 `TV<=0.001`、共享 `alpha_A=0.01`、support `[0.1,3.0]`、拟议 `C<=0.029`（即 `C/R<=0.01`）。TV 从 anchor alpha 中扣除，所以 stationary Bernstein 项使用 `alpha_A-TV=0.009`；单一 anchor 区间在三个 score comparisons 间共享，family size 为 1。对应现有 helper 的规划算术为随机半径 `0.585915 a_t m_pi`、总误差 `B=0.614915 a_t m_pi`、score 修正 `2B/R=0.424079`。连同 score-chain 最坏计划半径约 `0.386316` 和 score-chain `2TV=0.002` 扣减，在 score 均值取理论最大值 1 的理想上限下 LCB 约 `0.1876`，高于预设 `0.05`；这仅说明设计在最乐观算术下非空，不表示 coverage、效果或 anchor map 已成立。

这项选择明确排除“把 HMC 配置数量、间隔、ESS 或 bootstrap 次数直接当 IID 样本数”。IID Hoeffding `n_A=1000` 保留为次选，只有真实来源能证明每个单位相互独立、来自目标平稳分布，且同样的 scalar-map/support/common-bias bridge 通过审阅时才可启用。**当前 anchor evaluator 仍必须弃权**：先前全局 ensemble PP/A4P 拟合的质量是非线性整体统计量，不是每个 gauge configuration 自然产生的标量。除非给出一个预先固定、取值确实在 `[0.1,3.0]` 的状态映射，并独立证明其 stationary mean 与目标 `m*` 相差不超过 `C=0.029`，否则不得调用 Markov anchor 界或计算物理 score。统计/数学收据与新数据授权分别是不同门。既有 `F3_markov_sensitivity_v1` 生成于 IID anchor 是主路的旧合同版本；其中的 Hoeffding anchor 扣减和最佳情形 LCB `0.488744` 不代表当前 Markov-anchor 方案，保留为历史敏感度，不重写历史产物。

文字数据流：`独立 E-chain 状态 -> 固定标量映射及支持证明 -> anchor-chain 条件/gamma/TV receipt -> scalar-mean 到 global-fit m* 的 C bridge -> 与 score-chain 独立性 -> 计算 B 和 2B/R -> 全部门通过才进入 bounded LCB；任何 map/support/C/gap 缺失即 ABSTAIN`。本轮只改方法默认值与审计文字，没有新数据读取、coverage 模拟或物理测量；真实 anchor denominator 仍 `0/0/0/0`。

### 2026-11-25 接续复核：anchor-fit 区间桥仍不能安全实现

本轮复核向量 anchor handoff 后，没有读取 D/E、gap、validation 或 shared-holdout 输入。现有 `bounded_block_risk_anchor_vector.py` 只生成固定有界 feature 均值盒；其 diagnostic 把 `target_fit_interval` 与 common-bias `C` 留为 null。可复用的 two-state runner 目前只存在于 D-development archive 的 source snapshot，而任务主路径的 `statistics.py` 是单态拟合；不能把 archive runner 或当前 D-development 协方差自动视作已冻结的 E-anchor estimator。

要实现 sound branch-and-bound，至少还缺：每个 PP/A4P per-state feature 的**事前有限支持证明**、冻结的 feature→channel/time 映射、固定且可验证正定的协方差/regularization 及其误差处理、紧致的 mass/state-order 参数域、双态/三态与窗口 gate 的区间定义，以及从 `m*` 区间到 common-bias `C` 的独立论证。Wilson-like propagator/correlator 不能仅因格点有限或观测样本有限就视作有界；从已见 D 样本取 min/max 也不构成目标分布支持界。缺这些输入时，写 B&B 数值或 fixture 不会闭合物理 estimand，反而可能把假定误报为证书，所以本轮不新增伪通用 solver。

**支持界需要什么（解析判据，非测量）：**若某个固定 anchor feature 可写成 `f_j(U)=Re〈η_j,D_W(U)^{-1}ξ〉`，则有 `|f_j(U)|≤||η_j||·||ξ||/σ_min(D_W(U))`；若是 propagator 双线性 contraction `f_j(U)=Re[(D_W^{-1}ξ)†Γ_j(D_W^{-1}ξ)]`，则 `|f_j(U)|≤||Γ_j||·||ξ||²/σ_min(D_W(U))²`。所以一个足够条件是对合同允许的**整个 gauge-support** 证明统一的 `σ_min(D_W(U))≥δ>0`，再把 source/operator norm 和所有归一化分母的正下界一并纳入；也可直接给每个 feature 的更紧确定性包络。有限矩阵维数与 compact link 域本身不保证 `δ>0`：如果允许域闭包内可逼近奇异矩阵，逆算子就无统一上界。这里不声称本项目 `κ=0.14` 算符必有奇异配置，只指出当前没有此 uniform-gap theorem/receipt；观测样本的经验极值不能代替它。对协方差估计与拟合器，还需另证全盒内 eigenvalue floor、目标函数连续/紧致、全局 minimizer 集合与所有 gate 的区间稳定性，算法设置的 `1e-10` floor 不能自动界定 anchor sampling error。

具体流程仍为：`算符/源范数 + 全支持 σ_min 下界或直接 feature 包络 + 归一化分母下界 -> 每个 feature 的事前有限区间 -> 同时 anchor mean box -> 对冻结协方差/双态 PP+A4P 目标做全局区间传播 -> 所有 admissible minimizer 的 m* hull -> 独立 C bridge`。任一环没有来源或区间 solver 不能闭合，就在该环 `ABSTAIN`。这条推导是对“为何不能安全补一个 B&B solver”的可审查文字诊断，没有给项目数据添加数值。

文字流程：`独立 anchor feature 支持与 estimator/covariance receipt -> 同时 feature box -> 冻结 PP/A4P fit 的全局 minimizer enclosure -> m* hull -> 独立 common-bias C bridge -> review/授权 -> 才能进入确认；任何盒未闭合即 ABSTAIN`。本项实现/应用分母为 `0/0/0/0`（没有合格输入计划）；物理 score 仍为 null，TODO 保留。当前 CPU 侧没有能在不造假假设、不重跑已完成 synthetic 网格条件下关闭此证书缺口的合法动作。

### 2026-11-25 CPU 边界与 Markov 定理引用复核

对照 [Paulin corrected arXiv v5](https://arxiv.org/html/1212.2015v5) 逐条核验了项目使用的界：固定 score 的 block-chain Bernstein 路线标作 Theorem 3.11 / Eq. (3.25)，预声明时变 `f_i(X_i)` 路线标作 Eq. (3.26)，初始律的 TV 扰动标作 Proposition 3.15 / Eq. (3.29)。当前对应 helper / diagnostic 将这三种用法分开，且不声称估计 gap、TV 或 anchor bias；没有发现需要改写的定理编号或把 bootstrap/trajectory spacing 当 gap receipt 的说法。

本轮仅在 CPU 上重跑四组 Markov/anchor-vector 聚焦用例：**57 passed**。这是代码路径回归，不是 coverage calibration 或物理测量。anchor-fit B&B 仍缺事前 feature support、冻结的 E-anchor covariance/fit map 和独立 common-bias `C` bridge；Markov 认证仍缺 score-specific block-chain `gamma_ps` / TV receipts。没有再生成 synthetic 网格，也没有访问封存 split。因此当前合法工作边界仍是：补入可审阅的独立 receipts 后继续全盒拟合/认证；在此之前不增加伪通用 solver，维持 `NOT_READY/UNCERTIFIED` 和 `physical_score=null`。

本次后续复核补入上段的统一 resolvent 支持判据后，重新执行当前 checkout 的完整 Pion 测试文件集 `tests/test_pion*.py`：**180 passed**。这是 helper/schema 回归，不是 Markov 覆盖率、feature 有界性或 anchor-fit 证书；代码与物理状态未因此升级。

## 2026-11-25 我自行选定的 bounded block-risk 输入

用户已要求我自行给出方法输入。以下是可以直接作为下一版方案默认值的选择，**不是测量结果、收据或外部授权**。本节覆盖前文“等待用户选择 target、R、clipping、delta_star”的候选问题；经验量和状态仍按下文的封存/未认证规则处理。

| 输入 | 我选定的值 | 性质与理由 |
|---|---|---|
| 目标 | `m* = a_t m_{pi,0}`，S16T16 quenched Wilson ensemble、`kappa=0.14`、零动量、最低质量 valence isovector pseudoscalar 能级 | 目标定义取自 [Pion task specification](../../doc/pion_projection.md)；数值必须由独立 anchor 得到，不能从当前失败的单-cosh pilot 填入 |
| anchor/reference | 独立 E-chain 上的 candidate-blind 联合谱拟合：PP 的 `n=0,8,16` 三通道加局域 A4P；共享两态能量、各通道独立振幅，拟合 `t=3..8`，比较 `t_min=2,3,4` 及二态/三态模型；PP 偶折、A4P 奇折 | 这是新的参考协议选择；它不复用候选调参结果。协方差仍用冻结的 25% diagonal shrinkage 与 `1e-10` 特征值地板。通过门：`m0` 相对误差≤5%、拟合 `p>=0.01`、模型/窗口质量位移≤2.5 paired SE、PP/A4P 相容且无边界命中；任何一项失败即 reference unresolved |
| 预测域与归一化 | 两个预测质量都必须落在 `(0.1,3.0)` `a_t m_pi` 内；`R=2.9 a_t m_pi` | 取自当前固定拟合搜索域，只是保证 `|y_candidate-y_reference|<=R` 的合同域，不是物理质量先验 |
| score | `Z_i=clip(D_i/R^2,-1,1)`，其中 `D_i=(A-y_ref)^2-(A-y_candidate)^2`；失败 block 记 `-1`，全失败 comparison abstain | 预先固定 bounded estimand；不再对分数作随 block 变化的重标度 |
| 最小效应 | `delta_star=0.05 R^2=0.4205 (a_t m_pi)^2`；要求 familywise LCB `>0.05` | 把最大归一化损失差的 5% 选作最低有意义改善门槛；这是工程/研究判据，不是由旧 pilot 推出的物理常数 |
| 比较族与显著性 | `F=3`：候选对 local identity、tuned `H^32`、frozen signed-SLSQP；`alpha_total=0.05`, `alpha_score=0.04`, `alpha_anchor=0.01` | 三个比较均固定在 development 选择完成之后的 confirmation family 中；必须在报告里保留每个 comparison 的 planned denominator |
| score 依赖 | 主路选 fixed-score non-reversible block-Markov pseudo-gap Bernstein；block 是连续 5 个配置，固定同一个 score map。设计门槛：`N=4000` 个 scored blocks、`gamma_ps_lower>=0.20`、burn-in 8 blocks 后 `delta_TV<=0.001` | `F*delta=0.003<alpha_score`；按现有实现与剩余 `alpha=0.037` 计算，浓缩半径约 `0.3863`。这说明该证明路线很保守，旧 D receipt 的 20 个 length-5 blocks 远不足以给出非平凡 LCB。数值是下一版设计要求，不是现有 chain 的估计 |
| anchor 覆盖 | 主路：Markov pseudo-gap Bernstein，`n_A=4000`、`gamma_A>=0.20`、burn-in 8 后 `TV_A<=0.001`、`alpha_A=0.01`、support `[0.1,3.0]`；IID Hoeffding `n_A=1000` 仅作经收据证明的备选 | 共享 anchor family=1，stationary alpha=`0.009`；规划随机半径 `0.585915`、加拟议 `C=0.029` 后 `B=0.614915 a_t m_pi`，因此 `2B/R=0.424079`。全部依赖独立 anchor-chain gap/TV、固定有界 scalar map、目标偏差 C 和 score/anchor 条件独立收据；这些收据当前都缺，不能调用该界 |

既有 `F=2` 依赖/coverage 模拟是历史敏感度诊断；本次已按选定的 `F=3` 比较族完成纯公式敏感度图、CSV 和流程说明，见 [`F3_markov_sensitivity_v1/README.md`](F3_markov_sensitivity_v1/README.md)。图示网格含245个公式情景，其中140个可计算、105个因 alpha/LCB 条件弃权、0个数值失败；物理测量分母仍为0/0/0/0。规划点 `N=4000, gamma_ps=0.20, TV=0.001` 在假设 score mean 达到理论最大1时给出半径0.386316、最佳可能归一化 LCB 0.488744；这些只是条件算术，不是测量或覆盖证据。不要重跑 F=3 网格，也不要把 `F=2` 覆盖率移植到 `F=3` 合同。

![F=3 block-Markov 解析敏感度](F3_markov_sensitivity_v1/sensitivity.svg)

**目前不能由我填造的证据：**实际 `m*` 数值、score 与 anchor Markov chains 各自的 `gamma_ps` 下界、各自 burn-in/TV 收据、anchor scalar map/support/C 证明、两链条件独立 receipt 和 E-chain correlator receipt。旧的 D0–99 receipt 只对应 20 个长度 5 的候选块，既不证明 score-chain 独立性也不支持上述覆盖。现有 S16T16 reference gate 已失败；所以这些设计数值不能把状态升级为 `READY`，合同的物理数据收据保持缺失，`physical_score=null`，sealed E/gap/validation/holdout 继续关闭。

文字流程：`独立 candidate-blind E 谱拟合 -> 通过 reference/model gate -> 单一 bounded score map 与三比较族 -> 证明 score-block Markov gamma/TV -> 证明独立 anchor-chain scalar map/support/gamma/TV/C -> 对完整 N=4000 计划块计算 LCB -> LCB>0.05 且所有门通过才可申请新 confirmation；否则 ABSTAIN`。

**交接规则：**本文件下方较早的“等待用户选择 target/R/clipping/delta_star”均为历史记录，现由本节默认值覆盖；machine-readable contract 与公式诊断均已完成。后续不再重复相同合同/模拟工作，只补独立 E-chain reference、score-specific `gamma_ps`/TV 收据、anchor scalar-map/support/C bridge、anchor-chain `gamma_ps`/TV 和独立审阅/授权。bounded-IID Hoeffding 的1000个单位仅当真实 IID stationary units 有 receipt 时作为备选；同一 HMC 链的配置数、间距、ESS 或 bootstrap 次数均不能满足该假设。当前 Markov route 也不能在 scalar map 缺失时直接套用。无这些证据时保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`；不要读封存 split 或把 synthetic fixture 升格为实测证据。

## 决策状态

- 用户接受 **bounded block-risk** 作为一个独立 estimand；它不等价于原 ensemble-risk，也尚未给出物理分数认证。
- 继续保持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 和封存数据状态。不访问 E anchor、gap、validation、shared holdout；不启动 GPU/QUDA。
- 此文件给下一位 agent 的开工顺序。每项新诊断都要同时保留 planned/valid/failed/abstained 分母，并附图或可复查的文字流程图。

## 已完成且可复核的工作

1. [依赖图敏感度报告](../../results/pion_projection/bounded_score_dependence_sensitivity_20261123_v1/README.md) 给出有条件的图染色 Hoeffding 界、推导、输入假设和示意图。新版本 [bounded block-risk 校准报告](../../results/pion_projection/bounded_block_risk_calibration_20261123_v2/README.md) 补上总错误预算校验、anchor Lipschitz 条件、失败 block 的固定分母定义与替代稳健统计量的边界。
2. [独立 block/anchor receipt 审计](../../results/pion_projection/independent_block_anchor_receipt_audit_20261122/README.md) 核对了已有开发 receipts：100 个 D 配置可按 length-5 规则划成 20 个候选块；独立块数仍是 `NOT_ESTABLISHED`。trajectory 间距 5 和 block bootstrap 都不构成独立性证明。E anchor 只有计划，没有 correlator receipt，因此没有可用 anchor 值或 common-bias 界。
3. [`dependency_graph_bound.py`](dependency_graph_bound.py) 是纯解析 CPU 工具；[对应测试](../../tests/test_pion_dependency_graph_bound.py) 覆盖浓缩项、anchor/score alpha 总预算、失败编码和阈值反解。它不读取物理输入。
4. [`bounded_block_risk_score.py`](bounded_block_risk_score.py) 将每个计划 block 的配对平方误差差和显式成功掩码映射为 bounded score，失败 block 固定记为 `-1`，并按全部 planned block 计算条件 LCB；它不连物理 evaluator，始终返回 `physical_score=null`。测试见 [`test_pion_bounded_block_risk_score.py`](../../tests/test_pion_bounded_block_risk_score.py)。
5. [合成校准压力网格](../../results/pion_projection/bounded_block_risk_stress_20261123_v2/README.md) 横扫 `N, chi, alpha_s, alpha_A, B/R, failure_fraction, delta_star/R^2` 的 1,728 个情景，并输出分母表、失败/依赖/anchor 热图和 alpha 分配图。严格边界 `m_required >= 1` 被标成 `ABSTAIN`，没有裁剪成可行；这里的 “valid scenario” 仅指数学上可达，不是观测有效或物理认证。
6. [框架扩展点地图](../../doc/framework_extensibility.md) 总结 LatticeArena 可复用的 task/operator、measurement capability、search、score、state、ledger、artifact 接口及目前缺少的跨 task 集成层。
7. [bounded block-risk v1 合同草案](bounded_block_risk_contract_v1.md) 将 estimand、clipping/failure 变换、条件浓缩式、anchor Lipschitz 修正和缺失输入整理为独立版本化 handoff。当前 [`bounded_block_risk_contract_v1.json`](bounded_block_risk_contract_v1.json) 的 `selected_protocol` 已写入 2026-11-25 选定的方法默认值；实际 `m*`、依赖、anchor、common-bias 与 reference receipts 仍为 `null`。检查器只可给出 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`，不会认证物理分数。
8. [v1/v2 Markov pseudo-gap reports](../../results/pion_projection/bounded_block_risk_markov_gap_20261124_v1/README.md) are retained as historical artifacts; their displayed Bernstein constants match the corrected statement, but their original theorem citation was stale. The [v3 report](../../results/pion_projection/bounded_block_risk_markov_gap_20261124_v3/README.md) cites Paulin arXiv v5 Theorem 3.11 / Eq. (3.25), flags the author's correction to an incomplete earlier proof, and implements the Proposition 3.15 / Eq. (3.29) initial-law TV correction. It adds a 12-cell burn-in/TV what-if table and three fixed helper fixtures. That v3 implementation supported one fixed score function across blocks; the optional time-varying Eq. (3.26) route is now separately implemented and documented below. No report estimates the actual block-chain gap, post-burn-in TV, coverage, or physical score.
9. [合同结构检查器与报告](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261124_v6/README.md) 为当前 `DRAFT_NOT_READY` 评分草案提供 machine-readable JSON 与 fail-closed inspector。它检查图染色 Hoeffding 或固定-score Markov pseudo-gap 路线、stationary 起点或带 receipt 的 post-burn-in TV、`F*delta < alpha_score`、anchor 覆盖方法、总误差界 `B` 与共偏差子界 `C<=B`、`B >= random_coverage_radius + C`、`R` 与预测差界及独立 reference gate。合成的 Markov stationary/TV 形状只返回 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`；收据内容仍须人工审核。测试见 [`test_pion_bounded_block_risk_contract.py`](../../tests/test_pion_bounded_block_risk_contract.py)。

![依赖图染色与 block 数敏感度](../../results/pion_projection/bounded_block_risk_calibration_20261123_v2/dependence_sensitivity.png)

图中 `N=20`、`F=2`、`alpha_total=alpha_s=0.05`、`alpha_A=0`、无 anchor 偏差/阈值/失败只是乐观 what-if。色数界 `chi=1,2,3` 对应惩罚约 `0.607, 0.859, 1.052`；后者已超过 `[-1,1]` score 能达到的最大均值。该图没有估计实际 `chi` 或效果。

新增压力图将每个输入组合作为一个 planned synthetic scenario；1,728 个情景中 1,132 个数学上有可达均值、596 个因 `m_required >= 1` 应 `ABSTAIN`。场景加权的假设 block 汇总是 planned/valid/failed/abstained = `299520/269568/29952/0`；这些是假设分母，不是新的测量样本，也不代表独立块。测试覆盖严格等于 1 的边界与全 planned blocks 失败时的 abstention。

### 已知有限依赖图下的 Monte Carlo 覆盖诊断（合成，见 v2）

[Conditional coverage report](../../results/pion_projection/bounded_block_risk_coverage_mc_20261123_v2/README.md) 补上解析可行性网格没有回答的方法学问题：若依赖图已知，graph-color LCB 在有限样本下的覆盖/保守性，与错误使用 IID 惩罚相比如何。30 个 cell 横扫 `N={32,128,512}`、真实依赖范围 `m={0,1,3,7,15}`、失败率 `{0,0.1}`；每格 5,000 次 MC，`F=2`、`alpha_s=0.05`。有效 score 是 `0.2 + 0.8 tanh` 的对称滑窗噪声；`m+1` 个同余类使用互不重叠的高斯创新，故本合成过程的依赖图与色数界 `chi=m+1` 已知。paired failure mask 在两个 score family 间共享，失败 block 保留在 planned `N` 并编码为 `-1`。

![已知依赖范围下的家族覆盖率](../../results/pion_projection/bounded_block_risk_coverage_mc_20261123_v2/coverage_by_dependence.png)

正确 `chi=m+1` 的 graph-color LCB 在全部 30 个 cell 的实测 familywise coverage 均为 `1.0`（每格 5,000 次；最小 MC 95% Wilson 下界约 `0.9992`）。故意错误地用 `chi=1` 时，最差 cell `N=512,m=15,phi=0` 的 coverage 为 `0.8362`，MC 95% 区间约 `[0.8257,0.8462]`。这验证的是**已知合成 m-dependence**下公式的条件行为，绝不证明项目真实 `chi`。

![覆盖保证与正下界通过率的保守性权衡](../../results/pion_projection/bounded_block_risk_coverage_mc_20261123_v2/positive_certificate_rate.png)

graph-color LCB 在高 `m` 下虽保持覆盖，正下界通过率也可能降至 0（例如该模拟中 `m=15`），说明有限样本有效性与有用检出率是两项不同性质。MC denominator 分层保存：30/30 simulation cell 有效、150,000/150,000 replicate 完成；paired planned block events `33,600,000` 中 `1,679,993` 个假设失败并编码为最差分数，未删除。所有 replicate 下界/覆盖指示、种子规则、源快照和 SHA-256 都在报告目录。

此实验不含 anchor error（`alpha_A=0`）、不估计效应分布、没有物理阈值，并且用可证明的创新构造直接给定依赖图；真实流程仍须先证明 score-specific 图或带常数的 mixing bound。`IID`/`graph-color` 模拟差异不能用来替代那项证明，也不能把剪裁后 estimand 换回 ensemble-risk。

### 有限样本共同覆盖：依赖分数 + 独立 anchor（合成，见 v1）

[联合校准报告](../../results/pion_projection/bounded_block_risk_anchor_coverage_mc_20261123_v1/README.md) 补上上一版 `alpha_A=0` 的方法学缺口。16 个 cell 横扫 `N={128,512}`、已知依赖范围 `m={0,15}`、假设失败率 `{0,0.1}`、独立 anchor 样本数 `n_A={32,128}`；每 cell 5,000 个 replicate，共 80,000。`F=2` 的 score 误差预算为 `alpha_s=0.04`，anchor 双侧精确正态区间预算为 `alpha_A=0.01`，总计 `alpha_total=0.05`。score 生成器用已知 `m` 的滑窗高斯创新，anchor 误差与 score 独立；anchor 的 `sigma=0.05` 已知。这些都是明确的合成假设，不是从项目数据估得的参数。

![依赖分数与共享 anchor 的联合覆盖诊断](../../results/pion_projection/bounded_block_risk_anchor_coverage_mc_20261123_v1/coverage_and_utility.png)

在该生成器下，正确 `chi=m+1` 的 graph-color 规则 16/16 cell 均观测到零 false certificate；每格 5,000 次对应的最大 Monte Carlo 95% Wilson 上界为 `0.000768`。故意用 IID `chi=1` 时，最大误认证率为 `11.0%`（`N=128,m=15,phi=0,n_A=128`）；anchor 区间实测覆盖率跨 cell 为 `98.92%–99.22%`，标称 99%。图左下的正证书率展示效用损失：`N=512,m=0,phi=0,n_A=128` 为 `97.74%`，而 `m=15` 时为 0。零观测误认证只是有限次模拟结果，不是实际数据覆盖证明；正证书阈值 0 也只是演示值。

每 cell 保存分层分母：MC replicate、paired block event、family-block score、anchor estimate 和 anchor observation 的 planned/valid/failed/abstained 数。假设失败 block 留在计划分母并记 `-1`；all-failed replicate abstain。源码、随机种子、replicate 级结果、图、协议和哈希随报告保存。此诊断只验证**已知依赖图、独立且已知方差正态 anchor**下的联合校准路径；不估计真实 `chi`、anchor 覆盖、共同偏差、目标质量/物理效应，也不满足 reference gate。任务仍为 `NOT_READY/UNCERTIFIED`，`physical_score=null`，封存数据未访问。

### Anchor 分布稳健性：正态 z 区间 vs 有界样本 Hoeffding 区间（精确合成枚举）

[精确 coverage 报告](../../results/pion_projection/bounded_block_risk_anchor_robustness_exact_20261123_v1/README.md)补查前一项的正态模型假设。对三个均值为 0、方差同为 `sigma^2=0.05^2` 的二点分布（稀有上侧事件概率 `p={0.5,0.1,0.005}`）及 `n_A={16,32,128,512}`，枚举每格 `n_A+1` 个二项计数状态及其精确概率，不使用 Monte Carlo，也不读取 anchor/物理数据。

![有界非正态 anchor 的精确区间覆盖与宽度权衡](../../results/pion_projection/bounded_block_risk_anchor_robustness_exact_20261123_v1/coverage_and_radius_cost.png)

比较的正态 z 半径 `B_z=z_(1-alpha_A/2)*sigma/sqrt(n_A)` 使用生成器的 oracle 方差，但其 99% coverage 解释要求正态母体；有界独立样本 Hoeffding 半径为 `B_H=(U-L)*sqrt(log(2/alpha_A)/(2*n_A))`。稀有事件 case `p=0.005,n_A=16` 的 exact z coverage 只有 `92.2931%`，而 Hoeffding exact coverage 为 `99.9999999999%`；12 格内 Hoeffding 的最小 exact coverage 为 `99.8767%`，最大宽度代价 `B_H/B_z=8.959`。这说明可用分布无关界换覆盖保证，但 `2B/R` 可能变得很宽；它不证明项目 anchor 的支持范围或 iid 条件。

分母报告明确区分 2,064 个假设 anchor observations 与 2,076 个 exact count states；均为精确枚举的合成规划数量，不是物理样本或 MC replicates。Hoeffding 路径只有在 anchor observations 的独立性和事前已知有限支持均可证明时可用；支持未知、anchor 有系统偏差或配置间相关时，这个界不能认证。当前仍缺 E-anchor receipt、共同偏差界及其与 score 样本的独立性证据。正态和 Hoeffding 两条路都不能替代 reference gate；状态继续为 `NOT_READY/UNCERTIFIED`，`physical_score=null`。

### Planned-block 评分函数合同测试（CPU；未接入 evaluator）

`conditional_block_risk_lcb` 的数据流是：`D_i(A)=(A-y_ref)^2-(A-y_candidate)^2` → 对有效 block 计算 `clip(D_i/R^2,-1,1)` → 失败 block 记 `-1` → 以完整 planned `N` 计算均值与 graph-color LCB。四块测试例的原始差为 `[8,-8,2,NaN]`、`R=2`、掩码为 `[valid,valid,valid,failed]`，因此 bounded scores 为 `[1,-1,0.5,-1]`；block 分母 planned/valid/failed/abstained=`4/3/1/0`，单个比较结果的分母=`1/1/0/0`。全失败时 block 分母=`2/0/2/0`，单个比较结果分母=`1/0/0/1`，状态为 `ABSTAIN_NO_VALID_BLOCKS` 且不输出 LCB。这样区分了 block failure 与 panel-level abstention。

函数只实现合同算术；`chi`、anchor 覆盖和 `|y_candidate-y_reference|<=R` 都是调用方必须提供的条件，代码不会验证它们。函数对所有调用固定返回 `physical_score=null`；这项测试不访问任何 correlator/ensemble，也不证明依赖结构、anchor 或物理 reference。

### 颜色类 empirical-Bernstein 备选界（合成条件诊断，新增）

为判断 Hoeffding 是否能在低方差时减少保守性，增加了 [`bounded_block_risk_empirical_bernstein.py`](bounded_block_risk_empirical_bernstein.py) 和 [30-cell 对照报告](../../results/pion_projection/bounded_block_risk_empirical_bernstein_20261123_v4/README.md)。对事前固定的 dependency-graph coloring，在每个颜色类内应用 Maurer–Pontil Theorem 11 的有界独立样本 empirical-Bernstein 界，再以 `n_c/N` 加权；候选族与 `chi` 个颜色类用 `alpha_s/(F*chi)` 做 Bonferroni。颜色类只有一个 block 时退回 Hoeffding。原论文定理允许独立但不同分布的变量；仍要求类内联合独立，方差自适应不能推断或修复错误依赖图。

沿用已知 `m`-dependent 合成生成器，30 格、每格 5,000 个 paired replicate，graph-color Hoeffding 与 empirical-Bernstein 实测 familywise coverage 都是 `1.0`；每格 Wilson Monte Carlo 95% 下界最小 `0.9992`。功效并未普遍改善：`N=512, phi=0, m=0` 的正 LCB 率仅由 `0.9996` 到 `1.0000`；`m=1` 则由 `0.6994` 降为 `0.3550`；`m>=3` 两者接近零，EB 不优。颜色数增大后类样本缩小，EB 的加性项主导。全网格 replicate planned/valid/failed/abstained=`150000/150000/0/0`；失败 block 留在计划分母并记 `-1`。

因此目前保留 graph-color Hoeffding 作为主校准路线，只把 empirical-Bernstein 留作有已证明着色且颜色类足够大时的敏感度选项。该结果不证明真实图、anchor 覆盖、支持范围、common-bias 或物理目标；没有图色数来源时两者都必须 abstain。实现保留在 [`bounded_block_risk_empirical_bernstein.py`](bounded_block_risk_empirical_bernstein.py)；该替代路线的历史定向测试已按 2026-12-06 测试精简记录删除，原测试结果只作历史记录。图、分母、源码快照和 hash 保留在报告目录。

### Markov block-chain pseudo-spectral-gap 备选界（解析敏感度，新增）

[v3 敏感度报告](../../results/pion_projection/bounded_block_risk_markov_gap_20261124_v3/README.md)依据 Paulin 的 corrected arXiv v5 Theorem 3.11 / Eq. (3.25) 实现 non-reversible Markov-chain Bernstein 路径。把一个预先固定、非重叠的 score block 作为 block-chain 状态；依 Assumption 3.1，该齐次链需为 `phi`-irreducible、aperiodic、state space 为 Polish 且有唯一 stationary law，定理主体针对 stationary chain。对 `Z_i in [-1,1]` 可取 `C=2`、`V_f<=1`。令 `L=log(2F/alpha_s)`，用 worst-case `V_f=1` 解定理指数，得到

```text
epsilon_ps = [20*C*L + sqrt((20*C*L)^2 + 32*gamma_ps*L*(N + 1/gamma_ps)*V_f)] / (2*gamma_ps*N)
```

再以 `LCB = zbar - epsilon_ps - 2B/R` 接入现有 squared-error anchor correction；`alpha_s/alpha_A` 和原物理 reference gate 仍独立保留。这里必须用 block chain 自身的、可审阅的 `gamma_ps` 正下界；采样间隔、block bootstrap 或 empirical ESS 都不能替代。初始分布非 stationary 时还须单独加入 burn-in/初始律修正。全失败的 panel 继续按当前 helper 规则 abstain。

图比较 `N={20,50,100,200,500}` 与假设 `gamma_ps={0.005,...,1}`，固定 illustrative `F=2, alpha_s=0.05`，并以 `chi={1,2,4}` graph-color Hoeffding 惩罚作不同假设下的背景。scenario 分母 planned/valid/failed/abstained=`40/2/0/38`；valid 仅指在假设全部成立且所有样本分数取最大值 1 时，零阈值 LCB 才数学上可达。physical block-score 分母 `0/0/0/0`，没有测量。`N=20,gamma_ps=1` 的最优乐观半径仍为 `8.969`；`N=500,gamma_ps=1` 为 `0.493`。这是定理与 worst-case range term 的保守度，不是项目 mixing rate 或功效估计。

**来源支持的内容：**Paulin 当前 arXiv v5 的 Assumption 3.1 列出齐次、`phi`-irreducible、aperiodic、Polish state space 和唯一 stationary law；Theorem 3.11 / Eq. (3.25) 对 stationary chain 的同一固定 `f` 给出 pseudo-gap Bernstein 界，Proposition 3.15 / Eq. (3.29) 给出初始 law TV 扰动。作者说明此前版本（包括发表版）的一般状态 Bernstein 证明论证不完整，v5 作了修正。原文也给出时间变化的 `f_i` 路线 Eq. (3.26)，包含 `V_sum` 与 `M/k_ps`。固定函数与变时函数现由两个分开的 helper/合同分支实现；新的变时分支要求完整 score schedule、最小 maximizer `k_ps`、正的逐余数类方差和上界、anchor-score shift 界及对应 receipts，仍不替用户验证 receipts。见[原文](https://arxiv.org/html/1212.2015v5)。

**初始分布修正：**设 burn-in 后第一个 scored state 的 law `q_t` 满足 receipt 所支持的 `d_TV(q_t,pi)<=delta`。Prop. 3.15 Eq. (3.29) 使每个比较的事件概率额外至多 `delta`；`F` 个比较占用 `F*delta`，要求 `F*delta<alpha_s`，剩余 stationary score alpha 为 `alpha_s-F*delta`。score 在 `[-1,1]` 时，helper 对 operational finite-plan mean 再保守扣除 `2delta`。v6 contract inspector 已要求 stationary 模式的 `burn_in_blocks=0, delta=0` 或 post-burn-in TV、receipt 与 alpha 条件；它不验证 receipt 真伪。项目仍无 burn-in/TV receipt，不能用任意示意值替代。

## 可审阅的 estimand 与校准合同草案

令 `D_i(A)` 为预先限定的配对平方误差差，并定义 `Z_i=clip(D_i(A)/R^2,-1,1)`。bounded block-risk 是有限计划的 `theta_N=(1/N) sum_i E[Z_i | protocol, anchor]`；若有平稳性可简化为共同期望，但有界浓缩推导本身不要求同分布。它只针对这个 block 级 estimand，不替代 ensemble-risk 或物理真值。剪裁界限和剪裁前后的解释必须在看确认数据前冻结，因为 clipping 会改变 estimand。

若 planned block 数为 `N`，候选确认族为 `F`，score dependency graph 的一个可证明色数上界为 `chi`，且每个颜色类内部的 block score 在给定共享 anchor/protocol 后联合独立，则单侧惩罚为

```text
epsilon = sqrt(2 * chi * log(F / alpha_s) / N)
```

失败 block 不删除：记 planned 样本失败比例为 `phi_hat`，有效块观测均值为 `zbar_valid`，并把每个失败编码成最差改善 `-1`，则 `zbar=(1-phi_hat)*zbar_valid-phi_hat`。浓缩项仍使用全部 planned `N`，图也必须包含失败状态。若这类失败编码不符合科学问题，应改成单独、事前定义的 failure-augmented estimand，而不能只分析成功样本。

对平方误差差 `D(A)=(A-y_ref)^2-(A-y_candidate)^2`，有精确恒等式

```text
D(A)-D(m*) = 2 (A-m*) (y_candidate-y_ref)
```

所以 `|A-m*|<=B` 只能推出 `2B/R` 归一化偏差项，前提是预测差事前满足 `|y_candidate-y_ref|<=R`，且实际评分只有该平方误差差项。若加入拟合不确定性、方差惩罚或其他非线性组件，需逐项推导 Lipschitz 上界；不允许自动沿用 `2B/R`。

总不覆盖率须预先拆成 score 误差 `alpha_s` 与 anchor 覆盖误差 `alpha_A`，校准 API 要求显式传入全部 alpha 且检查 `alpha_s + alpha_A <= alpha_total`，避免把图示默认值误当物理设定。相应 lower bound 和规划边界为

```text
LCB/R^2 = zbar - epsilon - 2B/R
zbar_valid > (delta_star/R^2 + epsilon + 2B/R + phi_hat) / (1-phi_hat)
```

报告中的 `alpha_total=0.05, alpha_A=0` 仅是依赖图敏感度图的乐观演示，不是用户冻结的校准值。`N/chi` 只是代数记号，不是估计的 ESS。

块有界可阻止极端观测支配 Hoeffding 项，但剪裁不制造独立性。Paired block bootstrap、HAC/ESS、median-of-means 可作为敏感度检查；如果依赖结构/混合率未获证明，它们不能单独认证有限样本覆盖。trajectory 间距、RHS 数和 bootstrap 重抽样都不能当作独立 block 数。

## 当前下一位 agent 开工顺序（2026-11-25；只剩证据与授权门）

1. **reference：**自选的 candidate-blind 联合谱方案已进合同；旧 single-cosh `FAIL` 仍有效。只有独立 E-chain receipt 和数据授权到位后才运行新 reference；交付拟合残差/窗口与态数稳定性图、PP/A4P 一致性、边界命中表、planned/valid/failed/abstained 分母及独立审阅。任一 reference gate 失败就保持 unresolved。
2. **score dependence：**如未来获准，固定同一 score map、每 block 连续5个配置，按 `N=4000`、`gamma_ps>=0.20`、8-block burn-in 后 TV `<=0.001` 的预注册要求提交 score-specific 证明和 receipt。D0–99 的20个候选 length-5 blocks、trajectory spacing 和 bootstrap 不能代替这些证据。
3. **anchor：**合同主路选择 `n_A=4000`、`gamma_A>=0.20`、burn-in 8、post-burn-in `TV_A<=0.001`、support `[0.1,3.0]`、`alpha_A=0.01`、`C/R<=0.01`。先验证固定 scalar map、支持界、scalar target correspondence 和独立 C bridge；未闭合即不调用覆盖界。1000-unit IID Hoeffding 仅在真实 IID stationary units 有收据且同一 map/C 条件成立时作备选。不得用 ESS、trajectory spacing 或 bootstrap 代入 IID/gap 证明。
4. **独立审阅与确认：**只有 reference、dependence、anchor、source identity 与 common-bias receipts 全部齐全并获未封存数据/资源 owner 授权后，才运行 F=3 confirmation。任何缺项均 `ABSTAIN/NOT_READY`；不得读取 sealed split、启动 GPU/QUDA 或产生 `physical_score`。
5. **诊断交付：**每项都附图或可复查文字数据流，列清 planned/valid/failed/abstained、原因、剪裁前后 score、各误差扣减、`LCB` 和输入 hashes。现有 F=3 公式图与 CSV 已完成，不再重跑同一网格。

## 历史开工清单（已由 2026-11-25 自选输入更新替代）

1. **版本化评分合同及结构检查器已整理**：人类可读草案见 [`bounded_block_risk_contract_v1.md`](bounded_block_risk_contract_v1.md)，当前 null JSON 为 [`bounded_block_risk_contract_v1.json`](bounded_block_risk_contract_v1.json)，检查器见 [`bounded_block_risk_contract.py`](bounded_block_risk_contract.py)。下一步仍需研究者冻结 `m*` 单位/范围、`R`、剪裁函数、失败编码、目标 `delta_star`、`F` 和总 alpha 分配；现阶段不从 toy 或开发误差反推物理阈值。
2. **合成规划/覆盖诊断已完成：**1,728 点解析可行性网格、30-cell 已知 `m`-dependence MC、16-cell 共同 score+anchor MC、12-cell exact anchor-distribution 枚举，以及 30-cell color-class empirical-Bernstein vs graph-Hoeffding MC 均有图/表、明确分母和可复现输入。它们只检验已知合成图、正态或有界 iid anchor 条件下的公式/效用；不估计真实覆盖、支持或依赖。经验方差界没有显示对高色数网格的普遍功效改进，故不替代 Hoeffding 基线。
3. **两条 Markov 路线均有独立代码，但项目依赖证据仍未完成：**固定 `f` 用 Eq. (3.25)；预先冻结的时变 `f_i` 用 Eq. (3.26)，并保留 `M/k_ps` 原项。两路均需核验未封存 receipt 是否支持 block-chain 条件、`gamma_ps` lower bound、stationarity 或 post-burn-in TV 修正、以及 anchor 条件/联合界。时变路线另需 `k_ps` 最小 maximizer 证明、每个 residue class 的严格正方差和上界、schedule/variance/anchor-shift receipts。不要读取封存 E/gap/validation/holdout，也不得用 trajectory spacing、bootstrap 或 ESS 替代这些证据。没有 review 通过的 graph `chi` 或 Markov gap/initial-law 证据时保持 `ABSTAIN/NOT_READY`。
4. anchor 路径需要独立、匹配的 E correlator receipt，以及总误差界 `B` 的来源、显式 common-bias 子界 `C<=B`、两者的合并规则和与 score 样本的条件独立说明。v1 保守结构要求 `B >= random_coverage_radius + C`：正态区间需支持正态/已知方差；Hoeffding 需事前证明有限支持和 iid anchor 单位。两者都要给 coverage receipt，并报告 `2B/R` 的效用代价。多个待覆盖 anchor 时事前分配 `alpha_A`；同一个共享 anchor 供候选族复用不因 `F` 自动重复分配。现有 `n_A/sigma/alpha_A` 仅为合成设计值；尚无此证据时不要读取封存 E/gap/validation/holdout。
5. 通过独立审阅并获数据授权后，才进行确认测量；冻结候选族后报告全量 paired block 原始 score、planned/valid/failed/abstained、剪裁前后诊断、图色数来源、alpha 分配和 `LCB`。即使统计门通过，也必须单独通过原先失败的 reference/model-identification gate 才能产生物理分数。

停止规则：没有可审阅的 dependence bound、anchor bias 覆盖界或通过的物理 reference 时，输出 `ABSTAIN/NOT_READY` 并保持 `physical_score=null`；不以更窄的 bootstrap 区间代替缺失假设。

## 2026-11-24 本轮复核记录

- 对 Pion 依赖图、bounded block-risk、anchor 稳健性与经验 Bernstein 的 7 个 CPU 测试模块重跑：**54 passed**。这是公式/实现与合成诊断的验证，不是物理校准或 coverage 证明。
- 当前 PR #5 中，7 份已跟踪报告 manifest 的 **60 个**文件哈希全部匹配；三份 task TODO 中的 26 个本地 Markdown 引用均解析到已跟踪文件；三份 TODO 的 21 个 GitHub commit URLs 已通过 GitHub Git-tree API 核对，所有目标存在；7 个 README 文件的 /tree/ 链接已更正为 /blob/。
- 未读取封存 E/gap/validation/holdout，也未做 GPU/QUDA 测量；NOT_READY/UNCERTIFIED 与 physical_score=null 保持不变。
- 下一步仍需研究者提供 score-specific dependence receipt（或 block-chain gamma_ps 下界）、独立 anchor/common-bias 覆盖依据及物理 reference；没有这些证据时，后续 agent 应停止在 ABSTAIN/NOT_READY，不要重跑相同合成网格来替代缺失输入。

## 2026-11-24 跨任务复核同步

- companion PR #6 新增 Optimize degree-4 Chebyshev 系数在连续区间 `[-1,1]` 上的正性诊断，含报告图、区间最小值表、协议、分母和哈希；结果仅针对三个 synthetic fit，不能作为任意配置或物理算符的 PSD 证明。
- PR #6 源码/测试提交 `f25acababd490729328af1189a5934f56bde7f89` 上，9 个 Optimize/Wilson 专项 CPU 测试模块共 **65 passed**；后续报告提交为 `337bc99b87952c4c866c6f55ea000427c00273b5`。这不是完整仓库测试，也未运行 GPU/QUDA。
- 在后续 v5 inspector 与 Markov LCB follow-up 之前，复核 PR #5 的 Pion 报告为 7 个 tracked manifest / 60 个 payload 文件，PR #6 的 Optimize/Wilson 合计 10 个 manifest / 70 个 payload 文件，所有 SHA-256 匹配；三份 TODO 中 26 个相对链接均解析，28 个 GitHub commit/tree 链接均解析，带文件路径的目标均存在。
- Pion 的 bounded block-risk 合同及其 `NOT_READY/UNCERTIFIED`、`physical_score=null` 状态没有变化；仍需 score-specific dependence receipt（或 block-chain `gamma_ps` 下界）、独立 anchor/common-bias 覆盖证据和物理 reference。未读取 sealed 输入。

## 2026-11-24 Pion contract inspector follow-up

- 增加 machine-readable null contract 和纯结构检查器；`graph_color_hoeffding` 与 `markov_pseudo_gap_bernstein` 两个条件路线都能进入结构完整分支，但输出仅为 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`，始终 `certified=false`、`physical_score=null`、`data_access=none`。
- 检查器要求 anchor 的 total error bound `B`、common-bias 子界 `C<=B`、合并规则及各自 receipt；并按 normal/Hoeffding 路线检查已知 sigma/分布假设或有限支持/iid 单位字段。v5 进一步计算相应随机覆盖半径，并要求 `B >= random_coverage_radius + C`。当前合同所有物理与证据输入仍为 null。
- 合成报告为 6 个合同形状检查，planned/valid/failed/abstained=`6/2/4/0`；valid 只表示字段形状完整。v5 inspector 13 项测试通过；合计 8 个 Pion bounded-risk/dependence 专项模块 **67 passed**。
- 当前未访问 E/gap/validation/holdout、未运行 GPU/QUDA。真实 dependence receipt、anchor 覆盖/共偏差证据、`m*`/`R`/阈值与独立 reference 仍是外部输入；本诊断不关闭 Pion 物理门。
- 截至 v5 contract diagnostic 的当时复核，9 份 tracked Pion report manifest / 74 个 payload 文件通过 SHA-256；三份 TODO 的 34 个相对链接均解析到 tracked 文件，28 个 GitHub commit/tree 链接跨 7 个 commit tree 均有目标。该项保留为历史快照；当前报告/链接数量见下方 Markov LCB follow-up。

## 2026-11-24 Markov LCB software integration follow-up

- 将 `conditional_block_risk_markov_lcb` 接入 corrected Theorem 3.11；完整 planned block 数进入 Bernstein 半径与均值；有效 block 先按 `R^2` 缩放并裁剪至 `[-1,1]`，失败 block 记为 `-1`；all-failed panel abstain。helper 明确 anchor 条件假设，并实现 burn-in 后 initial-law TV 的 `F*delta` 概率预算和 `2*delta` finite-plan mean shift；始终 `certified=false`、`data_access=none`、`physical_score=null`。
- 新增 [v3 文字/图报告](../../results/pion_projection/bounded_block_risk_markov_gap_20261124_v3/README.md)：校正 theorem version/citation，保留旧报告及其历史 source snapshots，新增 12-cell TV 敏感度图/表、protocol、源码快照、哈希和三种 helper fixtures。synthetic comparison 分母=`3/2/0/1`，block-slot 分母=`10/6/4/0`；这些是固定输入算术，不检验理论覆盖率，也不提供项目 gap、TV 或 anchor 证据。
- [`test_pion_bounded_block_risk_markov_score.py`](../../tests/test_pion_bounded_block_risk_markov_score.py) 有 18 项测试，覆盖 corrected radius、TV 概率预算及均值修正、失败编码、全失败 abstention、anchor/fixed-score 条件说明和不合法输入。
- 实际 `gamma_ps` lower-bound receipt、score-specific Markov/stationarity 条件、anchor 覆盖/共偏差、用户冻结阈值和独立物理 reference 仍缺；不访问 sealed 数据、不运行 GPU/QUDA，状态不变。
- 本轮 Pion 相关 CPU suite 与报告/链接复核结果更新见下方最新记录；当前 Markov v3、contract v6 和测试文件需一起纳入 PR #5。

## 2026-11-24 Markov theorem-contract closure

- 按 arXiv v5 原文补齐合同边界：Markov route 必须声明固定 score function；要求 stationary initial law（zero burn-in/zero TV）或带 receipt 的 post-burn-in TV bound，并对 `F*delta < alpha_score` fail closed。测试 fixture 覆盖缺 receipt、alpha 被 TV 用尽、时变 score function 三类失败。
- contract v6 文本诊断共 10 个结构 fixture：planned/valid/failed/abstained=`10/3/7/0`；stationary 与 post-burn-in TV synthetic shape 均标为须人工审阅，物理输入仍 null。此处为历史快照；下方 v7/varying-score 更新已补 Eq. (3.26) 路线。
- Markov LCB 测试新增 theorem exponent 独立代数核对及 malformed-input fail-closed 检查；生成的两张敏感度图只使用固定分析网格。最终复核：9 个 Pion bounded-risk/dependence CPU test modules 为 **93 passed**；12 份已跟踪 Pion report manifest 覆盖 99 个 payload 文件，SHA-256 全匹配；三份 task TODO 的 43 个相对 Markdown 链接均指向 tracked 文件；`git diff --check` 通过。旧的 28 个 GitHub commit/tree 链接未在本轮更改，仍沿用前一轮已通过 Git-tree API 的检查结果。

## 2026-11-24 Eq. (3.26) time-varying score route

- 原文依据是 [Paulin corrected arXiv v5, Theorem 3.11 / Eq. (3.26), Remark 3.12](https://arxiv.org/html/1212.2015v5)。固定-score 的 Eq. (3.25) helper 保持不变；新增 [`bounded_block_risk_markov_varying.py`](bounded_block_risk_markov_varying.py) 计算变时 `f_i(X_i)` 的 Bernstein 置信半径及条件 LCB。此路线估计 `theta_N=N^-1 sum_i E_pi[f_i(X_i)]`；若 `f_i` 改变了原先的目标/归一化，可能是不同 estimand，必须先由研究者冻结并审阅目标等价性。
- 变时路线使用每个 `k_ps` residue class 的正方差和上界 `V'_r>=V_r`，`V'_sum=ΣV'_r`，`M'=(Σ√V'_r)/min√V'_r`，并在指数中保留 `M'/k_ps`。原文明确称是否能把 `M/k_ps` 替换为 1 尚不确定；实现不作该替换。`k_ps>N`、缺少任何 residue class、零/非有限方差上界、缺 schedule/gap/variance/k_ps/TV/anchor-shift receipt，或 `F*delta>=alpha_score` 都 fail closed。
- [`bounded_block_risk_contract.py`](bounded_block_risk_contract.py) 的 Markov 合同现在区分 fixed-score 与 time-varying score route；变时合同额外需要完整 score schedule receipt、最小 pseudo-gap maximizer `k_ps` 及 receipt、每个 residue class 的严格正方差和上界及 receipt、以及以 normalized score units 表示且至少覆盖现有 paired-loss `2B/R` 的 anchor shift bound 与 receipt。synthetic complete 仍只到 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`，并要求人工确认 schedule 是否保留目标 estimand。
- [Eq. (3.26) 图/文字报告](../../results/pion_projection/bounded_block_risk_markov_varying_20261124_v1/README.md) 包含 72 个公式敏感度格、`N={20,100,500}`、`k_ps={1,2,4,8}`、三个假设 pseudo-gap 下界、balanced/imbalanced 方差上界图、TV-alpha 表、部分失败/全失败 fixtures 与 SHA-256。情景分母 planned/valid/failed/abstained=`72/5/0/67`；`valid` 只表示若均值达到最大 1 则有可能超过零阈值。helper fixture 的 block-slot 分母 `20/18/2/0`；全失败比较保留 `4/0/4/0` 并 abstain。没有做 coverage Monte Carlo，因为真实 gap、`k_ps`、方差和 anchor receipts 缺失。
- 更新后的 [contract v7 结构诊断](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261124_v7/README.md) 有 14 个 synthetic contract fixtures，分母 `14/4/10/0`；新的 Eq. (3.26) 完整形状仍要求人工审阅，缺 schedule receipt、零 class variance 或 anchor shift 低于 `2B/R` 会被拒绝。两份报告均含文本流程图；变时敏感度另有图。物理状态、reference gate、sealed data 与 `physical_score=null` 均未变。
- 本轮 Pion 三个 Markov/contract test modules **62 passed**；完整 `test_pion_bounded_block_risk_*.py` + `test_pion_dependency_graph_bound.py` 专项 suite **116 passed**。合并本次两份新报告后，PR #5 共 14 个 tracked report manifests / 116 个 payload files，PR #6 共 10/70；全部 SHA-256 匹配。三份 TODO 的 47 个相对 Markdown 链接均存在；`git diff --check` 与提交前复核完成。
- **下一步给其他 agent：**不要再实现 Eq. (3.26) 或重跑相同的 72-cell 网格。只在研究者提供并 review 真实 `gamma_ps`/`k_ps`、逐类方差上界、`f_i` schedule、初始 law/TV 和 anchor-score shift receipts 后，比较 Eq. (3.25)/(3.26) 的可用性与功效；同时继续等目标 `m*`/单位/`R`/`delta_star`、独立 anchor/common-bias 证据和 reference gate。缺任一项时保持 `ABSTAIN/NOT_READY`，不得从模拟补值。


## 2026-11-24 Astra 输入审阅：候选端点与授权边界

GPT-6.2-Astra 子代理完成的是只读协议审阅，随后已关闭。它没有数据所有者或集群授权能力；本记录继续服从用户此前的决定：保持 NOT_READY/UNCERTIFIED、physical_score=null，封存 split 不读。

**候选端点（历史草案，不能直接冻结）：**在本机历史审阅分支 codex/continue-research-todos-20261123 的提交 f9603b4 中，protocol_fresh_20261120.json（SHA-256 1568592a9263bc3bbedd2d9c50ad740e307aa02175736f4deb795defccefa5e7）记载拟合域 mass_bounds=[0.1,3.0]、block_length=5、anchor IDs=[0,59]；配套 M2 草案（SHA-256 338e01ce31c22e4d51f89ce1eef60ca16649919e40ee7157d18b541cba2d97d1）将 m0 用格点单位报告。该文件不在 PR #5 当前树中，协议的 target/reference 字段仍为空，所以它只支持“可以把格点单位的 m0 作为待确认候选”；若将 m0 记作 a_t E0，是对时间格距单位的记号映射解释。它不证明端点是 pion 基态质量，也不证明这个区间是物理先验。若用户确认两支模型的预测都必须留在 [0.1,3.0]，当前评分合同里的预测差上界可取 R_pred=3.0−0.1=2.9；这只界定两支预测的最大差，不界定真值 m*、anchor common bias 或独立性，也不能替代用户对 clipping/estimand 的批准。

当前 PR #5 的 receipt 审计仍只支持 100 个 D development 配置可切成 20 个 length-5 候选块；独立块数 NOT_ESTABLISHED。E[0,59] 只是历史计划，没有 correlator/anchor receipt。trajectory spacing 和 block bootstrap 均不能补成独立性证据。

**下一位 agent 的具体工作：**先把上面内容作为待答决策卡，而不是修改 null contract。请研究者确认或改写：(1) endpoint 是否为格点单位 a_t E0，还是另一个 observable；(2) 是否接受 [0.1,3.0] 的预测域和由此得出的 R_pred=2.9；(3) 目标 m*、score clipping 与 delta_star；(4) 提供未封存 D receipt 可支持的 score-specific dependency graph/color bound，或 block-chain gamma_ps、stationarity/post-burn-in TV 和时变 score schedule 收据；(5) 独立匹配 anchor receipt、覆盖方式及 common-bias C 的上界。收到这些后先更新 machine-readable contract 和诊断；不访问封存 E/gap/validation/shared holdout。任一关键收据缺失仍 ABSTAIN。

文字数据流：D correlator 与 block IDs → 冻结预测域/score → 证明 dependency 或 Markov 条件 → 独立 anchor 与 C 界 → 全 planned denominator 的 paired block-risk LCB → reference gate；任一缺口即 ABSTAIN。此轮没有新测量，新增诊断分母 planned/valid/failed/abstained=0/0/0/0。

## 2026-11-24 shared abstention-state follow-up

PR #6 [`710eeb2`](https://github.com/Greyyy-HJC/LatticeArena/commit/710eeb27b5d94de37a646ee52ec743be18894786) extends generic `RunState` with a terminal `abstained` status and a required human-readable reason. A run may move from `not_run` or `draft` to abstained; it cannot silently move from abstained to draft/validated, and `score_or_null()` remains null. This change is on the separate PR #6 branch: the current PR #5 `core/state.py` has not yet incorporated it, and the task-specific Pion evaluator/contract inspector is not connected to `RunState`. Pion's existing `ABSTAIN/NOT_READY` outputs and sealed-data boundary remain unchanged. After the PRs are integrated, a future adapter may record a task-specific no-certificate reason, but it must not mark any stage validated or change the user's `NOT_READY/UNCERTIFIED` and `physical_score=null` decision. The repository-wide `python3 -m pytest -q` run passed **134 tests** on PR #6 head [`710eeb2`](https://github.com/Greyyy-HJC/LatticeArena/commit/710eeb27b5d94de37a646ee52ec743be18894786); this is CPU/software validation, not GPU/MPI physics validation.

文字流程：`missing dependence/anchor/reference evidence -> abstained(reason) terminal -> physical_score=null`; only a new run after reviewed receipts can begin a fresh validation path. This is a status-model extension, not evidence that the Pion dependence or anchor requirements are met.

## 2026-11-24 shared TaskSpec split preflight

PR #6 head [`3b9c772`](https://github.com/Greyyy-HJC/LatticeArena/commit/3b9c77201be97d300dfce98b0c3e0d67dc57146f) strengthens `core.specs.task_spec`: split values must be inclusive integer `[start,end]` ranges, start must not exceed end, names must be nonempty strings, and declared ranges must not overlap. Pion's current development/gap/validation ranges pass this structural preflight. The full repository test suite passed **134 tests** on that head.

文字数据流：`protocol 的 split endpoints -> TaskSpec 检查格式/闭区间/不重叠 -> downstream data loader 再核对实际 IDs 与 protocol hash`。前半段只能排除合同中写明的区间重叠；它不核验文件内容、receipt、独立性、anchor 覆盖或 reference，因此 Pion 的 `NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data gate 保持不变。

## 2026-11-24 shared ScenarioSpec/RunReceipt handoff

PR #6 head [`f209015`](https://github.com/Greyyy-HJC/LatticeArena/commit/f209015337b08f26e34b733771d56142a5288806) 新增 [`core/receipts.py`](https://github.com/Greyyy-HJC/LatticeArena/blob/f209015337b08f26e34b733771d56142a5288806/core/receipts.py)：`ScenarioSpec` 记录情景单位、假设、seed 与来源哈希；`RunReceipt` 记录按阶段拆分的 planned/valid/failed/abstained/not_run、失败/弃权/未运行原因、报告 payload 哈希和文字数据流。PR #5 纳入相同 API/测试后，Pion 的 [v8 bounded-risk contract report](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261124_v8/README.md) 成为合同检查消费者：14 个 fixture 为 `14/4/10/0/0`，10 个 blocker 均有原因，receipt 绑定 8 个 payload、外层 manifest 覆盖 9 项且哈希匹配。

另将已保存的 [known-graph coverage MC v2](../../results/pion_projection/bounded_block_risk_coverage_mc_20261123_v2/README.md) 只读包裹为 [shared-receipt overlay v1](../../results/pion_projection/bounded_block_risk_coverage_receipt_20261124_v1/README.md)：没有重跑 150,000 个 replicate；分别保留 scenario cells `30/30/0/0`、replicates `150000/150000/0/0`、paired block events `33600000/31920007/1679993/0` 和 family scores `67200000/63840014/3359986/0`（均按 planned/valid/failed/abstained）。后两种 failed 是预设的 synthetic Bernoulli 失败编码，不是测量失败；reason totals 与失败计数精确相等。receipt 覆盖 18 个 payload，外层 manifest 覆盖 19 项；原 v2 的 10 项 manifest 和报告副本也逐项核验。定向 contract+receipt tests 为 **35 passed**，coverage overlay 的 no-rerun/hash test 为 **1 passed**；当前 PR #5 全仓 suite 为 **164 passed**。

上述两个 saved-report receipt overlay 已在后续完成，见下节；不要重复构建 overlay 或重跑 Monte Carlo/公式网格。

## 2026-11-24 saved score/anchor 与 Eq. (3.26) receipt overlays

- [`joint score/anchor coverage receipt v1`](../../results/pion_projection/bounded_block_risk_anchor_coverage_receipt_20261124_v1/README.md) 只读验证并复制已保存的 80,000-replicate synthetic report，原图和源报告 manifest 保留；未重跑模拟。receipt 将 16 cells、80 cell-by-unit rows 展开为 replicate `80000/80000/0/0`、paired block event `25600000/24321134/1278866/0`、family block score `51200000/48642268/2557732/0`、anchor estimate `80000/80000/0/0`、anchor observation `6400000/6400000/0/0`。后两种 score failure 是假设 Bernoulli 编码，不是测量失败。receipt 绑定 21 个 payload，外层 manifest 覆盖 22 项，源 manifest 11 个 payload 均核验；图显示 synthetic known-graph 的 false-certificate rate 与 IID misspecification 对照，以及假设 known-sigma anchor coverage，不能支持项目 anchor 独立性、common-bias 或真实依赖图。
- [`Eq. (3.26) time-varying Markov receipt v1`](../../results/pion_projection/bounded_block_risk_markov_varying_receipt_20261124_v1/README.md) 只读复制并核验原 10-entry manifest；未重算 72 格公式网格或 coverage MC。receipt 分开记录 analytic cells `72/5/0/67`、TV what-if cells `6/0/0/6`、partial fixture block slots `20/18/2/0` 与 result `1/1/0/0`、all-failed block slots `4/0/4/0` 与 result `1/0/0/1`。它保留 Eq. (3.26) 半径与 `M/k_ps` 图，区分假设方差/gap/TV 输入和失败 fixture；这只是条件公式账本，不证明 theorem assumptions 或 coverage。receipt 绑定 20 个 payload，外层 manifest 覆盖 21 项。
- 两份 overlay 的 README 均有文字数据流，保留原图、源报告与分层分母；receipt `complete` 仅表示 planned 项均被记账，不能解释成物理有效或统计覆盖。anchor 与 Eq. (3.26) no-rerun/hash 定向测试共 **2 passed**；本轮 PR #5 完整 CPU suite 为 **166 passed**。receipt payload/外层/source manifest 核验结果分别为 anchor `21/22/11`、Eq. (3.26) `20/21/10`，SHA-256 全匹配；`git diff --check` 和四份项目说明中的本地相对链接检查通过。报告均保持 `physical_score=null`、sealed data closed。

**下一位 Pion agent 的工作：**CPU 侧已没有可通过重复 synthetic 网格解决的未决项。先让研究者审阅并冻结：目标 endpoint/单位、预测域与 `R`、score clipping 和 `delta_star`、family 与 alpha 分配；再接收未封存 D 数据对应的 score-specific dependency graph/color receipt，或固定/时变 Markov 所需 `gamma_ps`、stationarity/TV、schedule、`k_ps` 与 residue-class variance receipts；此外要有独立 anchor receipt、覆盖方式和 common-bias `C` 上界，以及 independent physical reference。按完整分母运行合同 inspector；缺一项就 `ABSTAIN/NOT_READY`。不得从这些 synthetic overlays 反推候选值、不得打开 sealed E/gap/validation/holdout、不得启动 GPU/QUDA 或把 receipt 完整性当成物理授权。

## 2026-11-24 GPT-6.2-Astra review and support-only Eq. (3.26) route

Astra 的只读结论没有提供可冻结的 Pion 物理输入或外部授权；它不能代替数据/资源 owner。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读取 sealed inputs。

为减少对理论最大化点与逐类方差收据的依赖，新增候选 route `markov_time_varying_support_gap_bernstein`，见 [`bounded_block_risk_markov_varying.py`](bounded_block_risk_markov_varying.py) 与 [contract inspector v9](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261124_v9/README.md)。若所有已编码的时变分数满足 `f_i∈[-1,1]`，则 `Var_pi(f_i)≤1`。独立 gap 下界 `g≤gamma_ps` 给出 `k_ps≤1/g`；实现以输入浮点数的精确有理表示计算保守整数上界 `K=ceil(1/g)`。对任意真 `k_ps`，将每个 residue class 方差上界统一放宽到 `ceil(N/k_ps)`，则 `M/k_ps=1` 且 `V_sum≤k_ps*ceil(N/k_ps)≤N+k_ps−1≤N+K−1`。因此令 `V=N+K−1`、`L=log(2F/alpha_s)`，分数和的保守浓缩半径 `t` 解 `g*t^2−40*L*t−8*L*V=0`，均值半径为 `t/N`。这是条件公式候选，不是 gap 估计；`g`、block-chain 假设和 score schedule 仍须独立验证。

v9 合同诊断为 15 个结构 fixture，planned/valid/failed/abstained=`15/5/10/0`；support-gap synthetic fixture 只表明字段合同能进入 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`。定向 Markov/contract tests 为 **54 passed**，PR #5 全仓 CPU suite 为 **176 passed**；v9 receipt 绑定 9 个 payload、外层 manifest 覆盖 10 个文件，SHA-256 全部匹配。输出仍保持 `physical_score=null`。时变 route 仍需 schedule、initial-law/TV、anchor-score shift 与独立 reference；新方法只免除精确 `k_ps`/逐类方差收据，不免除真实 gap lower-bound receipt。

**下一位 Pion agent：**不再重复 Eq. (3.26) synthetic 网格。先让研究者确认评分目标与单位、预测域/`R`、clipping、`delta_star`、候选族和 alpha；然后只用未封存的 D provenance 审查 score-specific graph 或 block-chain/gap receipt，以及 stationarity/TV、完整 schedule 与 anchor 偏移。若使用 support-gap route，提供独立 `gamma_ps_lower` receipt 并审计是否足以让这个最坏界有用；若提供 `k_ps`/逐类方差证据，也可沿 exact-k route。两条路线均须独立 anchor 覆盖/common-bias 证据和 reference。输出保留公式、依赖流、planned/valid/failed/abstained 分母与失败原因；输入不全就 `ABSTAIN/NOT_READY`。不解封数据、不补示例值、不启动 GPU/QUDA。

## 2026-11-24 time-varying LCB 收据接口闭合

本轮复核发现旧文件尾部的第二个同名 `markov_time_varying_score_lcb` 会遮蔽共享核心入口；已删除重复实现，使精确 `k_ps`/逐类方差路线和 support-gap 路线分别只有一个定义。两条 helper 现在都要求 SHA-256 形状的 dependence-evidence、block-chain 和 `gamma_ps_lower` 收据；精确路线另外要求 variance、`k_ps`，support-gap 路线保留 schedule、initial-law/TV 与 anchor-shift 收据。合同检查器也对每条 Markov 路线检查 gamma 下界收据，且仅校验格式/存在，不读取或认可收据内容。

- [contract v11 结构诊断](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261124_v11/README.md) 有 16 个 synthetic checks，planned/valid/failed/abstained=`16/5/11/0`；新增缺失 Markov gamma 收据反例。报告含文字决策流，明确所有 Markov 路线都要 chain/gap/evidence receipts。
- [Eq. (3.26) v3 解析诊断](../../results/pion_projection/bounded_block_risk_markov_varying_20261124_v3/README.md) 保留图和文字流程；72 个假设解析格 planned/valid/failed/abstained=`72/5/0/67`，部分失败 fixture 为 `20/18/2/0`，全失败为 `4/0/4/0`。本次未做 coverage Monte Carlo，也未访问任何测量/封存输入。
- 定向合同/变时 helper tests **62 passed**；完整仓库 CPU suite **184 passed**。两份新报告的 payload manifest 均逐项通过 SHA-256 核验（各 10 个 payload）；helper 现在只剩两个预期入口定义。报告与测试仍只验证结构、算术和收据字符串格式，不建立真实链 gap、anchor 独立性、统计覆盖或物理 reference。

文字数据流：`planned bounded scores + valid mask -> shared LCB core -> require schedule/chain/gap/initial-law/anchor receipts -> retain failed slots at -1 and full N -> conditional bound or ABSTAIN -> physical_score=null`。用户对研究输入/外部授权的最新答复是继续保持 `NOT_READY/UNCERTIFIED` 与 sealed data closed，因此 Pion TODO **保留**。下一位 agent 不应再次询问相同授权或重跑 synthetic 网格；只有收到目标/单位/`R`/clipping/`delta_star`、依赖或 Markov receipts、独立 anchor/common-bias 界和 reference 后，才更新合同并运行新的诊断。缺一项继续 abstain；不访问封存 E/gap/validation/holdout，不启动 GPU/QUDA。

## 2026-11-25 当前 Pion 接手点

前文关于目标、单位、`R`、clipping、`delta_star`、family 与 alpha 的提问已由本轮选定默认值覆盖；不得再次向用户询问这些方法选择。后续合同和 `F=3` 敏感度诊断见本文件末尾 2026-11-25 续记。实际 gap/TV、独立 anchor 与 common-bias/reference receipts 仍未提供，故不得输出物理分数或解封数据。

## 2026-11-25 自选输入后的 CPU 合同与 F=3 诊断

- [`bounded_block_risk_contract_v1.json`](bounded_block_risk_contract_v1.json) 现包含方法选择：目标与参考拟合协议、`R=2.9`、`delta_star/R^2=0.05`、`F=3`/alpha 分配、length-5 与 `N=4000` 计划、`gamma_ps>=0.20`/burn-in 8/TV `<=0.001` 要求，以及 1000 个 bounded-IID anchor 单位和 `C/R<=0.01` 设计门。**测量/独立审阅 receipts 仍为 null**；不得把规划阈值理解成已测 gap、TV 或 anchor 证据。
- [`bounded_block_risk_f3_plan.py`](bounded_block_risk_f3_plan.py) 生成的 [`F=3` 诊断包](F3_markov_sensitivity_v1/README.md) 展示 `N/gamma_ps/TV` 半径及最佳情形 LCB，并附 CSV、SVG、protocol 与 SHA-256。公式网格分母 planned/valid/failed/abstained=`245/140/0/105`，全部是解析情景；新的物理 block/anchor 测量分母是 `0/0/0/0`。在所选演示点 `N=4000, gamma_ps=0.20, TV=0.001`，epsilon=`0.386316`，扣除 TV 与 anchor 修正后的最大可能 LCB=`0.488744`。这只说明在所有设计假设成立且样本均值达到理论最大 1 时，阈值 0.05 可达；并未估计项目 gap/TV、coverage 或效应。
- 文字流程：`独立 E-chain reference gate -> 固定 bounded score/F=3 -> 审阅 block-chain/gamma/TV receipts -> 独立 anchor coverage+C -> 全 planned N 的 LCB -> >0.05 才能进入另行授权的 confirmation；缺 receipt 则 ABSTAIN`。
- Pion bounded-risk 与依赖图专项回归：`tests/test_pion_bounded_block_risk_*.py tests/test_pion_dependency_graph_bound.py` **139 passed**；其中新 contract/F=3 模块 **37 passed**。未运行 Pion 全仓测试；未读取 E/gap/validation/holdout，未做物理测量或 GPU/QUDA 运算，`physical_score=null` 与 `NOT_READY/UNCERTIFIED` 保持不变。

**下一位 Pion agent：**不要再重跑合成网格或把上述最佳情形当项目效应。只接收并独立审核 score-specific block-chain/gamma 与 post-burn-in TV receipts、1000 个独立 anchor 的 coverage 和 common-bias `C` receipts，以及 candidate-blind E-chain reference 拟合结果。任何缺项都保留 `ABSTAIN/NOT_READY`；只有新的未封存 confirmation 输入和数据 owner 授权到位后才能计算物理 bounded block-risk。GPU/QUDA 仍需单独资源授权。

## 2026-11-25 Markov-aware anchor fallback 完成（条件式软件/公式）

- 由于 `n_A=1000` 的 Hoeffding route 只有在 1000 个真正独立、平稳 anchor 单位时才成立，本次新增 [`bounded_block_risk_anchor_markov.py`](bounded_block_risk_anchor_markov.py)：固定有界 anchor scalar 的 pseudo-gap Bernstein 覆盖半径，支持独立 anchor-chain `gamma_ps` 下界、burn-in 后 TV 预算、support cap、common-bias `C` 及 `2B/R` score 修正。anchor 区间被三项比较共享，因此 anchor coverage 用 family size 1；post-burn-in TV 按 Paulin Prop. 3.15 Eq. (3.29) 从 `alpha_anchor` 中扣除。它不把 score-chain 的 TV mean-shift 重复加到 anchor CI。
- [`bounded_block_risk_contract.py`](bounded_block_risk_contract.py) 与 null 合同现允许 `markov_pseudo_gap_bernstein` anchor route，并 fail closed 要求：每个 anchor-chain state 的固定有界 scalar map、其目标 `m*` 对应/bias 桥接、独立 anchor-chain 和 gap 收据、stationary 或 post-burn-in TV 收据、support/common-bias/score-independence 收据。结构完整也只到 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`。
- 新增 [`bounded_block_risk_anchor_markov_20261125_v1`](../../results/pion_projection/bounded_block_risk_anchor_markov_20261125_v1/README.md) 分析包，含 175 个 `n_A/gamma_ps/TV` 公式情景的分母表、敏感度图、文字流程、协议和哈希。情景分母 planned/valid/failed/abstained=`175/140/0/35`；TV=`0.01` 的 35 格因耗尽 `alpha_anchor` 而弃权。所选备选点 `n_A=4000, gamma_A=0.20, TV_A=0.001` 仅为条件规划算术：random radius/R=`0.202040`、B/R=`0.212040`、`2B/R=0.424079`；在 score mean 假设为理论最大 1 且使用当前 score-chain 计划时，最佳 LCB=`0.187605`。它比 IID n_A=1000 规划惩罚 `0.122940` 更保守，不能当作更高功效方案。真实物理 anchor 与 score 测量分母仍为 `0/0`。
- **关键适用性限制：**该定理要求每个链状态有固定 scalar `f(X_i)`。当前 candidate-blind PP/A4P ensemble-level nonlinear fit 不自动构成这种逐态 scalar；必须另行定义/审核状态映射，并用有证据的 `C` 桥接到全局拟合 `m*`。因此这条 fallback 尚不能用于当前 E-chain 拟合；没有 mapping/gap/TV/bias receipts 时继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不触碰封存数据。
- 理论依据：[Paulin corrected arXiv v5, Theorem 3.11 Eq. (3.25), Proposition 3.15 Eq. (3.29)](https://arxiv.org/html/1212.2015v5)。独立标量函数、Markov gap、TV 和 bias 这些条件都必须真实成立；解析图只展示假设变化如何改变覆盖半径，不做覆盖率 Monte Carlo。
- Markov fallback 是为依赖结构可被证明时提供覆盖路线，并非自动优于 IID Hoeffding；当前最关键的未解方法点是从全局联合拟合输出到逐 anchor-chain state 有界 scalar 的合法映射及其 `C` 界。
- [`contract_diagnostic_20261125_v13`](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261125_v13/README.md) 增加 Markov anchor complete/missing-map/alpha-exhausted 三类合同 fixture；结构检查分母 `19/6/13/0`，所有物理字段仍保持 null。两个新报告的 payload/outer manifests 与 receipt payload hashes 均逐项匹配；Pion bounded-risk/dependency 全部 13 个专项模块 **142 passed**，PR #5 当前 head `2427dff` 的全仓 CPU suite **189 passed**，`git diff --check` 通过。

文字流程：`IID receipt 有效 -> bounded-IID Hoeffding；否则 -> 固定 scalar-per-anchor-state 映射 + 独立 anchor gamma/TV 收据 + target-bias bridge -> Markov Bernstein CI(alpha_A-delta_A) -> 加 C 得 B -> 减去 2B/R；任一输入缺失 -> ABSTAIN/NOT_READY`。

**后续只剩实证门：**独立 reviewer 需审阅 scalar map 是否估计同一 `m*` 及其 `C` 界；owner 需提供真实 anchor chain、其独立 `gamma_ps` 与 stationarity/post-burn-in TV receipts，以及与 score chain 的条件独立证据。不得把本分析点的 `gamma_A`、TV 或单位数当实测输入，也不要将 Markov route 当作 IID route 已成立。

## 2026-11-25 可选向量 anchor 均值盒（不改主合同）

为避免把 PP/A4P ensemble-level 非线性拟合误写成逐配置标量，新增可选 helper [`bounded_block_risk_anchor_vector.py`](bounded_block_risk_anchor_vector.py)。对同一 anchor-chain state 的 `d` 个预先固定、有界实值 feature，逐坐标调用既有 corrected Markov Bernstein 半径，并以 family=`d` 作 union bound。若初始 law 的路径级 TV 上界为 `delta_A`，联合事件一次性支付该项后使用 `alpha_A-delta_A`；不把同一个 path-level TV 误乘 `d`。坐标 `j` 的半径为

```text
r_j = min(U_j-L_j, BernsteinRadius(n_A, gamma_A, family=d,
                                    alpha_A-delta_A,
                                    variance <= (U_j-L_j)^2/4,
                                    centered_abs <= U_j-L_j))
I_j = [max(L_j, mean_j-r_j), min(U_j, mean_j+r_j)]
```

联合 box 在共同链、固定 feature、事前 support、合法 pseudo-gap 与 stationarity/TV 假设下覆盖 `E[f]`。之后仍须对冻结的 candidate-blind PP/A4P fit map `g(mu)` 在整个 box 上做可审计的全局区间传播，只有 `g(box)` 唯一且有界时才可得到 `m*` 区间；未收敛、非唯一、碰边界、特征支持或协方差条件不成立时一律 `ABSTAIN`。由该区间导出的 common-bias `C` 和与 score chain 独立性仍要独立 receipt。**当前 helper 不做 `g(box)`，`target_fit_interval=null`、`common_bias_bound_C=null`，未接入主合同，也不替代 selected IID/标量 Markov route。**

[向量 anchor 诊断包](../../results/pion_projection/bounded_block_risk_anchor_vector_20261125_v1/README.md)包含文字数据流、协议、fixture 结果、RunReceipt 与 SHA-256。4,000 行确定性正弦/余弦只用于公式算术 fixture，不是 Markov path、配置、coverage Monte Carlo 或物理数据；输入的 `gamma_A=0.20`、TV=`0.001` 和三维 support 均为假设。诊断分母 vector box=`1/1/0/0`、feature coordinates=`3/3/0/0`；拟合目标区间与 `C` 未计算。该 v1 收据的 helper 源哈希匹配提交 [`dc6831e`](https://github.com/Greyyy-HJC/LatticeArena/commit/dc6831eae462f26f7b4be858fff4a4148d802988)。随后提交 [`27001ea`](https://github.com/Greyyy-HJC/LatticeArena/commit/27001ea68cc902c122fcb89b49a8b6cc577355b2) 加入超范围数值输入 fail-closed；当前 anchor-vector tests **11 passed**，Pion bounded-risk/dependency 专项 **153 passed**，PR #5 全仓 CPU suite **200 passed**。v1 报告的 receipt 与 outer manifest 均逐项匹配其对应文件哈希。

文字数据流：`fixed bounded per-state feature vector -> componentwise Markov intervals -> family-d union bound -> joint mean box -> certified frozen-fit image g(box) -> m* interval + independent C bridge -> score LCB`。当前实现只到 `joint mean box`；后续先需推导并实现对既定 PP/A4P estimator 的 verified interval image，再用 synthetic edge fixtures 检查单值/非唯一/边界/跨奇异面等 abstention。未完成该区间映射与独立审阅前，不把此路写为可认证 anchor 方法，不估物理 `m*`，也不打开封存输入。

## 2026-11-25 RunState 与 Pion 合同诊断接线

PR #5 的 [`core.RunState`](../../core/state.py) 现与 PR #6 一致支持有原因的终态 `abstained`。Pion 合同诊断 [v14](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261125_v14/README.md) 把 operator/reference/numerical/statistical/comparison 五个物理认证阶段明确记录为 abstained，`physical_ready=false`、`score=null`；RunReceipt 单列该 gate 分母 `5/0/0/5`。19 个 synthetic schema fixture 仍单独计为 `19/6/13/0`；合并后的 receipt 分母为 20 项、planned/valid/failed/abstained=`24/6/13/5`。`complete` 只表示所有 schema 检查和无证书 gate 都已记账，不代表物理测量或认证。

v14 文本表格逐项列出 blocker；`physical_score=null`、`NOT_READY/UNCERTIFIED` 和 sealed-data 边界不变。定向 `test_pion_bounded_block_risk_contract.py tests/test_framework.py tests/test_receipts.py` **57 passed**；改动后的 PR #5 全仓 CPU suite **201 passed**。报告快照包括 `core/state.py`，其 receipt/manifest 哈希均由测试逐项复核。未来拿到授权后必须建立新 RunState，不能将当前 abstained 状态直接推进成 validated。

## 2026-11-25 本轮继续复核：区间映射的真实前置条件

当前唯一仍可讨论的向量 anchor 方法工作是把联合均值盒传播到冻结的 candidate-blind PP/A4P 拟合；现有代码没有拟合器、均值支持收据、固定协方差收据或区间优化器。不得用观测样本 min/max 冒充对单态 correlator 的有限支持，也不得只在盒中心或角点重跑非线性拟合后声称覆盖整个盒。

后续实现前须先把拟合输入精确定义为单个 anchor 状态的 24 维向量（PP `n=0,8,16` 与 A4P，`t=3..8`，按协议奇偶折叠），并取得每一维的事前有限支持证明；固定或同时覆盖协方差/正则化输入；写明两态/三态模型、质量与振幅参数域、优化容差及 reference 的窗口/模型接受门。之后对整个联合均值盒和全部全局极小值做可审计的区间 branch-and-bound，返回所有可接受 `m0` 的外包区间。若无法证明全局最优、映射不唯一、质量碰边界、协方差/模型门在盒内翻转，或区间过宽以致 `C` 无法闭合，就 `ABSTAIN`。区间结果仍须由独立 reviewer 审核，并另有 target-bias/common-bias `C` 与 score-chain 独立性收据。

文字流程：`证明 24 个 feature 的固定支持 + 协方差输入 -> simultaneous mean box -> 全盒/全全局极小值区间求解 -> 对每个 admissible m0 检查模型与窗口门 -> 输出 m0 hull 和数值证书；任何未封闭子盒、退化协方差或多解 -> ABSTAIN`。在上述前置条件尚无数据来源时，不为形式完整而编写会接受未经证明支持的“认证”API，也不重跑 synthetic 网格。Pion 当前测试记录仍为 anchor-vector **11 passed**、bounded-risk/dependency **153 passed**、PR #5 全仓 CPU **200 passed**；这些仅是现有软件验证，不覆盖拟合映射。

## 2026-11-25 当前接手结论

本文件开头已冻结研究设计默认值；旧日期段落中“请研究者选择目标、`R`、clipping 或 `delta_star`”均是历史记录，不再是开工要求。现阶段没有证据支持打开 anchor/reference/validation 数据，用户要求维持 `NOT_READY/UNCERTIFIED` 与 sealed data closed，因此本 TODO 保留。下一步是接收独立 E-chain reference 与 anchor-chain 的 feature-support、gap/TV、协方差、`C` 和独立性 receipts，先由独立 reviewer 核准，再实现/运行全盒拟合映射；物理 `m*` 与 bounded score 仍为 `null`，不得由公式 fixture 补值。


## 2026-11-25 本轮可用输入盘点（仅 tracked tree）

我核对了 PR #5 工作树中 `tasks/pion_projection/` 与 `results/pion_projection/` 的 Git 跟踪文件名。匹配 `.csv/.npz` 的文件属于 coverage、敏感度和合同诊断包；没有发现作为新输入的逐配置 correlator、独立 E-chain reference 或 anchor-chain receipt。任务 README 提到被 `.gitignore` 排除的 `.cache/pion_projection/propagators/`，本轮没有检查该缓存，因此本盘点不代表缓存或外部存储中不存在可用配置。

当前下一步仍是由数据 owner 提供可访问且身份/分割清楚的独立 E-chain 与 anchor receipts，再审核有限支持、gap/TV、协方差、common-bias `C` 和 score-chain 独立性；没有这些输入时，不运行区间拟合映射或 confirmation，保留 `NOT_READY/UNCERTIFIED`。

## 2026-11-25 继续推进：现有 D-chain reuse audit 的边界

本轮只读了本机已存在的 Optimize D-chain adapter/reuse audit 摘要，没有打开 `.cache/pion_projection/propagators/` 文件。该摘要记载 D0–99 point propagators 的 byte-hash 检查为 100/100、最大记录 residual 为 `9.997510675285575e-11`；同时明确 Pion reference gate 为 `False`。这些是已有本地 ignored-results 报告中的开发输入审计记录，不是本轮新测量，也没有随 PR #5 打包。

该结果只能支持“开发 split 的缓存身份与 residual receipt 可供后续 RunSpec 检查”，不能提供独立 E-chain reference、anchor feature 的有限支持、Markov `gamma_ps`/TV、common-bias `C` 或 target/score 覆盖。文字流程：`D0–99 propagator hashes/residual receipt -> Pion reference gate 仍失败 -> 不得据此生成 m* / anchor coverage -> 继续等待独立 E/anchor receipts`。不读取可能包含其他 split 的 cache，不读取封存输入，也不把该 adapter receipt 当作物理 reference。

## 2026-11-25 继续推进：开放 D 参考拟合归档与向量 anchor 区间映射方案

开放 S16T16D IDs 0–99 的既有参考拟合、两态诊断与 effective-mass 图已归档在 [`d_development_reference_archive_20261125_v1`](d_development_reference_archive_20261125_v1/README.md)，附原说明、四张图及源输入/输出 hash manifest。单态拟合 `a_t m=1.0961829 ± 0.00305` 的 approximate fit p=`1.081e-15`，两个窗口偏移 `20.41σ`、`15.78σ`，故冻结 reference gate 为失败。事后两态拟合的 p 值为 `0.90–0.997`、窗口偏移降至 `0.86σ`/`1.92σ`，但 `[6,7,8]` 的激发态 bootstrap 碰上界，条件数约 `2.99e5`；effective mass 在 `t=7` 随 sink power 仍从 `1.034` 变化至 `1.093`。这说明增加模型自由度能吸收 D 开发样本中的曲率，却没有稳健识别 excited state 或独立确定 `m*`。它是既有 D-development 诊断归档，不是新测量；E anchor、validation、gap、shared holdout 和 confirmation 均未打开。

文字流程：`开放 D0–99 -> 单态 reference gate FAIL -> 两态拟合改善 in-sample p-value -> 晚时窗碰界/条件数约 3e5 -> effective mass 仍随 t 与 sink power 变化 -> 不升级为独立 E anchor / score coverage`。

### 2026-11-25 runner 数值重放复核

随后从本地根 checkout 找回四个原分析 runner；四个 SHA-256 均与归档 provenance 一致。只将 D0–99 `development.npz` 和同 generation 的 provenance 复制到临时目录，并从 provenance 重构对应 protocol 后，单态关键点值与历史摘要相差极小，两态质量/误差/p-value/条件数摘要在 `rel_tol=2e-9, abs_tol=2e-12` 下相符，有效质量 point/median/q16/q84 摘要最大绝对差为 0。单态窗口 z 的相对差约 `10^-7`，所有原 gate verdict 不变；JSON/NPZ 字节哈希不同，故不是 bitwise reproduction。具体数值表和路径身份见 [`runner_replay_audit.md`](d_development_reference_archive_20261125_v1/runner_replay_audit.md)。

该重放只证明 recovered local source 对开放 D 样本的数值摘要可复现；精确15文件 runner/dependency source closure 已归档在 [`source_snapshot/`](d_development_reference_archive_20261125_v1/source_snapshot/README.md)，逐文件 SHA-256 和源 revision 见 `source_manifest.json`。`replay_protocol.json` 是从开放 D provenance 重构的语义协议，其 canonical fingerprint 与 D NPZ 的 `18ed…` 一致，但不是原始 JSON 字节副本。PR 活动模块本身仍与该快照不同，重放必须显式使用快照；D 输入数组和锁定 runtime 未打包，所以仍不能从 PR 零准备 standalone rerun。后续若有获准分发路径，可单独提供开放 D 输入与 runtime lock；不得因此打开 E/gap/validation/shared holdout。该核对不改变 reference `FAIL`、`NOT_READY/UNCERTIFIED` 或 `physical_score=null`。

### 向量 anchor `g(box)` 的可验证全局区间映射：后续设计，不是已认证算法

当前 Markov vector helper 只覆盖逐态固定 feature 均值的同时置信盒；它不覆盖非线性拟合输出。今后只有在精确 fit map、协方差/正则化、参数有界域及 acceptance gates 均冻结且来源可审阅后，才实现 branch-and-bound。令 24 维固定 feature 的同时均值盒为 `X`，冻结模型参数为 `theta`，对每个模型/窗口定义唯一的目标函数 `Q(theta; x)=(x-mu(theta))^T W (x-mu(theta))`，其中 `W` 必须是固定且可验证正定的权重矩阵，或其不确定性也被联合区间覆盖。不得让观察到的 anchor 数据改变时间窗、协方差、正则项、模型、参数域或边界。

理论证书流程：

1. 将 `X` 与每个紧致参数域 `Theta` 分成子盒；区间算术为每个 `(X_k, Theta_l)` 计算 `Q` 的外包下界。对 `X_k` 找一个经整个子盒核验均可行的固定参数 `theta0`，计算 `sup_{x in X_k} Q(theta0; x)` 作为该盒内全局最小值的可行上界；找不到时细分 `X_k`，不能用中心拟合替代。
2. 仅当 `inf Q(X_k,Theta_l) > sup Q(X_k,theta0)` 时，才可证明 `Theta_l` 中没有任何 `X_k` 的全局最小值并剪枝。其余子盒继续细分；二态、三态和全部事前允许的窗口都要纳入，模型选择/窗口门在子盒内不确定时保留所有可能接受的分支。
3. 对全部未剪枝参数盒投影 `m0` 并作向外舍入，形成包含所有可能全局最小值的 `m0` hull。报告各模型/窗口的 objective lower/upper gap、expanded/pruned/unresolved 子盒数、参数边界命中与模型门翻转；必须证明域外不存在遗漏的全局极小值。
4. 只有所有盒都闭合、模型/window gate 在相关盒内确定、协方差保持正定、最小值映射唯一且 `m0` 区间有限/窄到预先约定的 bias bridge 才可进入独立 review。多解、未闭盒、最小值贴边、协方差退化、门限翻转或数值 gap 未闭合一律 `ABSTAIN`。该 `m0` 区间本身不提供物理 model-bias/common-bias `C`，也不证明 anchor 与 score chain 独立；这两者仍需分开的 receipts。

图文交付应至少包含 `X -> interval fit -> admissible global-minimizer boxes -> m0 hull/C bridge -> ABSTAIN or human review` 的流程图，以及每次细分的 objective bound/gap 与 unresolved/pruned 分母图；同时逐项保留 planned/valid/failed/abstained。解析已知最优解的线性/二次小模型、双极小/近退化模型、最优值贴边、协方差奇异、模型门在盒内翻转和故意预算耗尽应作为实现验证 fixtures。上述是理论可行路线和证书要求；因当前精确拟合器、事前 feature support/covariance receipts 与 E anchor 映射均缺失，本轮没有编写会把未经证明输入包装成“认证”的 API，也没有运行新的模拟网格。

当前决定不变：D0–99 只可作为已观察 development 诊断；Pion reference/anchor/dependence/`C` 门仍缺，`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data closed 不变。下一位 agent 可先审阅本归档并据此冻结真实 E-anchor estimator/parameter/gate 规范；收到独立 E 与 anchor-chain receipts、feature support、协方差及 `gamma_ps`/TV/独立性证据之后，才实现区间证书，并交独立 reviewer 复核。

### 非线性拟合区间求解的降维机会（有条件的方法建议）

若最终冻结的 finite-`T` PP/A4P 模型确认为每个态对 mass 非线性、对各通道振幅线性（PP 使用偶折 cosh basis、A4P 使用奇折 sinh basis），可在 branch-and-bound 中用 variable projection 消去振幅，避免直接搜索 10 维两态或 15 维三态参数。把 24 个拟合特征写成 `x`，mass 参数写成 `m`，按通道构造设计矩阵 `Phi(m)`，固定权重 `W=C^{-1}`，无约束线性振幅时 profile objective 为

```text
Q_prof(m;x) = x^T W x
              - x^T W Phi(m) [Phi(m)^T W Phi(m)]^{-1} Phi(m)^T W x
```

前提是 `W` 经验证正定、`Phi^T W Phi` 在每个保留 mass 子盒上满秩且其逆/解有可靠区间界；秩变、近简并 mass、条件数过大、任何拟合约束/截断或模型门不确定均不得用普通 float64 伪逆静默继续，应细分并出具 rank/condition interval 或 abstain。若冻结合同对振幅加符号/幅度约束，需把内层改为有验证界的凸二次子问题，不能套用上式的无约束闭式投影。mass 域、最小 state gap、边界、PP/A4P 归一化与 covariance 都必须先冻结；不得从本次 D 样本反推它们。

该路线只降低优化维度，不绕过“找全所有全局最小值”证明，也不能修复 D0–99 暴露的谱不可辨识。定向数值诊断应覆盖已知两态/三态的精确解、双极小与近简并、质量触边、`Phi` 降秩/高条件数、协方差奇异、PP/A4P 模型门在盒内翻转，以及 branch budget 耗尽。报告图建议画 `m0` 认证 hull 随 subdivision budget 的收敛带、每轮 `expanded/pruned/unresolved` 盒数和 objective gap；始终保留全局最小值未证明时的 abstention denominator。该为 conditional algorithm proposal，未实现、未测试，也未对物理数据作推断。

### 2026-11-25 继续推进：仅靠区间支持的 anchor 偏差桥必然太松

新增[common-bias 可行性图文诊断](../../results/pion_projection/anchor_bias_feasibility_cpu_20261125_v1/README.md)与 [`anchor_bias_feasibility_diagnostic.py`](anchor_bias_feasibility_diagnostic.py)，只读取已冻结的 Pion 方法合同并代入既有 corrected Markov 公式，没有读取 correlator、receipt、cache、sealed split 或运行新模拟。按当前设计 `N=4000, gamma_ps=0.20, TV=0.001, F=3`，score 半径为 `0.386316`；`n_A=1000, alpha_A=0.01` 的 IID anchor 随机半径为 `0.051470 R`。即使真实 score 均值达到理论最大 1，要超过 `delta_star/R^2=0.05` 仍必须有 `C/R < 0.229372` 的 common-bias 界。选定 `C/R<=0.01` 的最好情形 LCB 是 `0.488744`；若只凭两者都在 `[0.1,3.0]` 的范围事实，则只能给平凡 `C/R<=1`，其最好情形 LCB 降为 `-1.491256`，不可能通过。故 clipping/有限支持可以支持浓缩界，但不能替代 estimator-specific 的 anchor-to-target 偏差桥。

公式敏感度 CSV 的 planned/valid/failed/abstained=`101/101/0/0`；物理证据 gate=`1/0/0/1`。新增专项测试 **3 passed**，当前 `tests/test_pion*.py` **183 passed**。这给出了必要可行性门槛，不是 `C` 的估计或证明，也不把 Pion 状态提升为 ready。下一步应先明确可逐 anchor state 计算的固定 scalar map、证明它和拟合目标的偏差界 `C/R<=0.01` 并提供独立 receipt；如果只能得到 `C/R` 接近平凡 1 的界，则应维持 `ABSTAIN/NOT_READY`，或另行研究并冻结不同 estimand，不能靠扩大同一 synthetic grid 解决。

## 2026-11-26 本轮接手边界复核

本轮用项目虚拟环境复跑 `tests/test_pion*.py`：**183 passed**，并把未决证据门与交接说明更新到现有 PR #5。此处测试只核验现有 bounded-risk、Markov、合同和 runner 边界，不产生新测量或 anchor/reference receipt。

依照“sealed data closed”约束，本轮不打开 E、gap、validation、shared holdout 或 confirmation，也不启动 GPU/QUDA。方法默认值已由前文选定；仍缺的真实输入是：(1) 独立、candidate-blind E-chain reference 及拟合 receipt；(2) 可逐 anchor state 计算、与同一 `m*` 目标相连的固定 scalar/feature 映射，含其支持域、协方差与完整拟合门；(3) anchor-chain 和 score-chain 的独立性、stationarity/burn-in、`gamma_ps` 或其它可证明依赖界及 TV receipts；(4) 经独立审阅的 common-bias 上界 `C/R<=0.01`，或承认当前 `C/R` 无法达到该设计门并另行审议 estimand。缺其中任一项，bounded-score 仍为 `ABSTAIN/NOT_READY`，`physical_score=null`。

下一位 agent 不再重复已完成的 D0–99 runner replay、F=3/Markov sensitivity 或 common-bias 公式网格；只在数据 owner 明确提供上述未封存、身份绑定 receipts 后，执行 mapping/contract review 与预先约定的区间映射诊断，并给出图或逐步骤文字、planned/valid/failed/abstained 分母。

### 2026-11-26 框架扩展点同步

已把本轮 `F=3` score-Markov 与独立 anchor-Markov 两条条件路线、各自的错误预算和未认证边界同步到 [`framework_extensibility.md`](../../doc/framework_extensibility.md)。跨任务 typed evidence-envelope/RunState gate 和 source-byte gate 均已实现；Pion estimator、真实物理 receipts 与最终物理 evaluator 仍未接线。

Pion adapter 现已把显式 source-root/path byte verification 接入 task metadata gate；后续本地 evaluator 仍须等实际 scalar anchor map、E reference 和独立 receipts 到位，才可连接 `bounded_block_risk_anchor_markov.py` 的单态区间、目标映射和 `C` bridge，并用 `wrong-chain / wrong-support / stale-hash / missing-TV / incomplete-denominator` 负例 fail closed。当前 map、E reference、独立性、`gamma_ps`/TV 与 `C/R<=0.01` 仍未具备；不得用 schema 例子、D0–99 或 synthetic coverage 补填。维持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 和封存输入 closed；图文流程及 planned/valid/failed/abstained 分母要求继续适用。

### 2026-11-26 通用证据 envelope 元数据合同

在 [框架扩展图](../../doc/framework_extensibility.md)提出的依赖/物理证据 envelope 上，新增 [`core/evidence.py`](../../core/evidence.py)：记录 task/evidence kind、chain ID/split/state unit/manifest hash、observable map hash 与支持单位、method/version/assumptions、dependence mode、Markov `gamma_ps`/burn-in/TV、confidence family/allocation、source hashes 和 reviewer receipt。`inspect_evidence_envelope` 只返回 `SCHEMA_COMPLETE_NOT_CERTIFIED` 或明确 `ABSTAIN`；`inspect_distinct_chain_identities` 检查 chain ID 与 manifest 不冲突，但固定返回 `independence_proven=false`，不把不同名字/哈希冒充独立性证据。Wilson 类输出可将 support unit 明确写成传播后的 `a_s*a_t*F`，Pion anchor 与 score 则保留各自 chain identity。

测试夹具覆盖 Pion anchor/dependence、Optimize bounded-risk、Wilson force-bound 三类元数据；missing Markov gap、wrong chain、wrong force unit、stale source hash、missing reviewer receipt、reused chain identity、incomplete denominator 均触发弃权。聚焦的 `test_evidence.py + test_receipts.py` 为 **16 passed**；再与全部 Pion、framework 文件合跑后为 **211 passed**。所有新样例均是 synthetic schema fixtures，`certified=false`、`physical_score=null`。文本流程：`冻结 task expectations -> 校验 typed envelope/单位/hash/review + RunReceipt denominator -> 缺项或错配即 RunState ABSTAIN -> 合同齐全最多到 draft -> task adapter 另行验证来源字节和数学/物理声明`。

本项关闭的是跨任务元数据/字节身份前置，不是 Pion 物理 evaluator 接线或 anchor 证书。task adapter 已将 run-receipt denominator、distinct-chain identity bookkeeping 与显式 source-byte gate 连接到 `RunState`；真实 scalar map、chain/split IDs、获授权 source files、error budget 与独立审阅仍未到位。在这些真实 receipts 到位前，不能把 envelope/hash-complete 升格为 anchor coverage、common-bias `C` 或 bounded-score pass；E/封存输入继续关闭。

### 2026-11-26 共享 evidence schema v2 复核

复核发现 v1 仅凭 `review.status=reviewed` 和 receipt/scope 两个哈希就能满足独立审阅字段门，无法区分自审、作者审阅和独立审阅；同时依赖假设若误传成单个字符串，会被旧规范化逻辑拆成字符后接受。PR #5 已将 schema 升为 v2：显式要求 `reviewer_role_claim` 和 `independence_claim_sha256`，`require_review` 仅在角色声明为 `independent` 时通过；字符串形式的 dependence assumptions 现在拒绝。此字段只记录声明与声明文件哈希，不能认证审阅者身份、利益冲突或声明真实性；真实独立性仍需外部核验。

验证：`tests/test_evidence.py tests/test_receipts.py` **18 passed**；`tests/test_pion*.py tests/test_evidence.py tests/test_framework.py tests/test_receipts.py` **213 passed**。负例涵盖缺 independence claim、role=`author`、错误声明 hash、依赖假设字符串、错链/单位/来源和 incomplete denominator；所有结果仍 `certified=false`、`physical_score=null`。文字流程：`schema v2 结构检查 -> 声明为 independent 且 review scope/hash 齐全 -> 外部核验实际声明与源字节 -> task adapter/RunState -> 最多 draft；任一步缺证据则 ABSTAIN`。

此项修复不关闭 Pion 的物理 TODO。后续仍需真实 scalar anchor map/support、独立 E reference、score/anchor stationarity 与 gap/TV receipts、`C/R<=0.01` 论证及独立审阅；不打开封存 split，不把声明字段或合成夹具当成物理证明。

### 2026-11-26 多 evidence envelope 原子 gate

新增 [`apply_evidence_bundle_gate`](../../core/evidence.py)，在一个 RunState stage 上先检查多份 named envelopes、各自的 frozen expectations/source hashes 和选定 chain-identity pairs；只有所有成员通过才调用单 envelope gate 做一次 `draft` 转移。任一 envelope 错配、required hash 映射为空/缺失或 anchor-score chain/manifest 身份冲突，都将该 stage 原子弃权，避免部分链先进入 draft 后留下不一致状态。身份不同只通过 bookkeeping 检查，返回值始终 `independence_proven=false`。

新增 `tasks/pion_projection/evidence_adapter.py`，将 `anchor_coverage` 与 `score_dependence` 两份 envelope 接到同一个统计 stage：检查 operator/reference/numerical 前置 stage、F=3 的 alpha 配置、score map/support、两条链各自 `gamma_ps>=0.20`、burn-in `>=8`、TV `<=0.001`、anchor Markov support、`C/R<=0.01`、必需 receipt/source hashes，以及 `score_family_blocks=12,000` 和 `anchor_units=4,000` 的完整 planned denominator。12,000 是每个 F 比较使用 N=4,000 blocks 的合计；anchor denominator 是烧入后 4,000 个标量状态，另记录 8 个 burn-in 状态。进入 `valid` 的 score 必须已按失败规则（失败 block 记 `-1`）生成有限值。不同 chain ID 和 manifest 只做身份防重，不证明独立性。adapter 正控最多推进到 `draft`；所有 source hash 仍需外部核验。调用者提供的 `C/R` 数值只经过上限检查，adapter 不从原始 receipt 字节重新计算，后续 evaluator/reviewer 必须将该声明与 hash-bound receipt 核对。

当前 4 次 generic synthetic bundle-gate 调用的输出是 `1 draft / 3 abstain`；每次使用的测试 `RunReceipt` 是 planned/valid/failed/abstained=`2/2/0/0`，并非物理分母。新增 7 个 task-adapter 测试；`tests/test_pion_evidence_adapter.py tests/test_evidence.py tests/test_receipts.py` **28 passed**，Pion/evidence/framework/receipt 合集 **223 passed**，全仓 CPU 套件 **227 passed**。所有 positive fixture 均为 synthetic schema 测试，不代表真实 anchor-score 独立、coverage、`gamma_ps`/TV 或 `C`。

文字流程：`operator/reference/numerical validated -> anchor + score envelope -> 核对 F=3 defaults、gamma/TV、C/R、hash links 与 12,000/1,000 分母 -> 显式映射 13 个 source 文件并核验实际字节 -> 缺项/错配一次性 ABSTAIN -> 元数据与字节齐全最多 DRAFT -> evaluator 仍需核对物理假设`。Pion 物理 evaluator 尚未接线，真实 `m*`/anchor map/reference 和 sealed data 状态不变。

### 2026-11-26 Pion source-byte gate 接线

共享框架新增 [`verify_source_bytes`](../../core/source_integrity.py) 与 `apply_evidence_bundle_gate_with_source_bytes`。Pion adapter 现默认要求调用方提供显式 `source_root` 和 `score`/`anchor` 两路相对路径映射；缺 root/map 即弃权，文件缺失记 `abstained`，字节哈希不符/越界记 `failed`。只有全部 hash 相符且原 Pion 合同/分母通过，统计 stage 才进入 `draft`；不会进入 `validated`。为了继续测试纯 metadata 合同，synthetic fixtures 显式设置 `require_source_bytes=False`，不代表生产入口。

临时文件 fixture 绑定完整 13 项 source 文件（score 6 项、anchor 7 项）：通过分母 `13/13/0/0`；将 common-bias receipt 文件替换后为 `13/12/1/0` 并弃权；不提供路径 map 也弃权。`tests/test_pion_evidence_adapter.py tests/test_evidence.py tests/test_source_integrity.py` **35 passed**；PR #5 全仓 CPU suite **239 passed**。文字流程：`hash-bound score/anchor envelopes -> caller-specified root + 13 relative paths -> byte digest and denominator -> mismatch/missing => ABSTAIN -> all bytes + task metadata complete => DRAFT only`。

这仅证明本次读取的临时字节与调用方提供的哈希相符，不认证哈希的授权来源、原始数据 provenance、reviewer 身份、anchor/score 独立性或 `C/R` 物理界；不锁定读取后的文件变化。当前没有真实 E-chain、anchor-chain 或 receipt 文件，本轮未访问缓存、reference、sealed split 或 GPU。后续待独立 source package 和 review 到位后，把相对路径映射接到真实 task reader；然后分别复核两个 chain 的身份/分割及 estimator 物理内容。Pion 仍保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 同一 source snapshot 供 Pion score/anchor reader 与 gate 复用

shared [`core/source_integrity.py`](../../core/source_integrity.py) 新增 `capture_source_snapshot`，Pion adapter 现接受 `score` 和 `anchor` 两路 immutable `SourceByteSnapshot`，bundle gate 对 13 个注册文件重算同一份捕获 bytes 的 SHA-256。默认总捕获上限 64 MiB；匹配文件才可由 `snapshot.read_bytes(name)` 提供给 reader，缺失、hash mismatch 或超限仍逐项留在分母，不能推进到 draft。

Pion 实际数组读取入口 [`common.load_data`](common.py) 也新增可选 snapshot 参数：指定 `source_name` 后，它从 `snapshot.read_bytes` 得到的同一份 bytes 直接通过 `BytesIO` 交给 `numpy.load`，原有 configuration ID、protocol fingerprint、shape 与 finite checks 保留。新 synthetic NPZ fixture 在捕获后替换磁盘文件，`load_data` 仍读出原始数组；未传 snapshot 的已有调用仍走路径读取，所以 production evaluator 尚未切换。

文字流程：`expected hash + NPZ relative path -> capture once -> common.load_data parses snapshot bytes and checks IDs/protocol/shape/finiteness -> same snapshot goes to gate -> byte map complete => draft / any required source missing or invalid => abstain`。另一个 score/anchor synthetic bundle fixture 在 capture 后覆写 anchor common-bias 文件，仍核验 `13/13/0/0` 并停在 draft；PR #5 的 shared evidence/source integrity/Pion adapter focused suite **43 passed**，完整 CPU suite **247 passed**。这验证的是 synthetic NPZ/source-byte API，不是生产 score/anchor evaluator。

边界：`common.load_data` 的 snapshot route 是显式可选项，当前 `experiment.py`、`candidate.py`、`axial.py` 调用点仍走旧路径；Pion adapter 也仍接收调用者单独给出的 `C/R`、map identity 和 envelope。故这次没有证明真实 evaluator 的输入就是过 gate 的 bytes，也不认证 digest authority、anchor/score 独立性、`C/R<=0.01` 或 reviewer 身份。下一步是将一个获准的 evaluator 入口改成构造单一 score/anchor snapshot、通过 `load_data` 使用其中的 measurement bytes，并从该读取对象派生 manifest/summary/receipt 后传入同一个 adapter snapshot；用读入数组、summary、source hashes 一致性及改写原路径、缺失/错 hash/超限/route 缺失等 fixture 验证。实际 E-reference、anchor 标量图、独立性/gap/TV 与 common-bias 证明仍缺；继续 sealed-data closed，不运行 GPU，保持 `NOT_READY/UNCERTIFIED` 和 `physical_score=null`。

### 2026-11-26 Pion `bundle_for` 的 development snapshot 路径

原有 `spec.bundle_for(run)` 现在支持额外的只读 snapshot 调用形式 `bundle_for(source_snapshot=..., source_names=...)`。该形式要求 provenance 与 development NPZ 两个名字恰好齐全、从 snapshot bytes 解析 provenance protocol，再由 `common.load_data` 对同一 retained NPZ bytes 检查 configuration IDs、protocol fingerprint、形状和有限值，最终构造只含 `development` 的 bundle，并在 manifest 记录两份 source hash/path 映射。此入口没有 validation/gap 参数；若多给 validation 源则拒绝。旧 path compatibility 模式仍保留，仍会读取 development 与 validation，因此 sealed-data 流程必须使用显式 snapshot 形式且不能把验证 split 放入 snapshot。

文字流程：`development provenance + development NPZ -> bounded snapshot -> bundle_for(snapshot) -> protocol/hash/ID/shape/finite checks -> development-only bundle + source hash record`。合成 NPZ 在 capture 后覆写原文件，bundle 仍返回捕获数组；source-files denominator `2/2/0/0`，`validation` 不在 bundle 中；malformed provenance、snapshot 缺项与额外 validation 名称均被拒绝。`tests/test_pion_source_snapshot_reader.py tests/test_pion_agent.py` **7 passed**。此回归不读任何 Pion measurement；真实测量文件 denominator `0/0/0/0`。

这把 snapshot 接入通用 Pion measurement bundle 入口，但并未切换 `experiment.py`、`candidate.py`、`axial.py`、`ranking.py` 的默认数据通路，也未构造 score/anchor 两条统计证据 envelope。此处提出的 development-only fit/risk snapshot 接线随后已在本文件“development 拟合入口的 snapshot 接线”和“development snapshot 拟合/风险摘要与产物 hash manifest”两节完成；`candidate.py`、`axial.py`、`ranking.py` 默认路径仍未切换。validation、E-reference、anchor 与 gap 等仍须按用户封存要求保持未读取；只有在支持域、依赖、common-bias 与 identity-bound receipts 齐备后才可给统计 adapter 传完整 envelope；当前仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 Pion development 拟合入口的 snapshot 接线

`experiment.develop(output, source_snapshot=..., source_names=...)` 现可从 bundle reader 取得唯一 development 数组，并将确切 NPZ/provenance 哈希与 `development_source_read_mode=immutable_snapshot` 写入冻结提交。该路径要求 checkout 中的 protocol 与捕获 provenance 完全相同，输出目录必须为新目录且不得和输入树重叠；输出未复制 measurement NPZ，因此 `evaluate()` 在没有一份哈希匹配的 colocated development NPZ 时会明确停止。`candidate.run_candidate()` 对这类 snapshot-only submission 也在导入 CuPy/MPI/PyQUDA 前拒绝执行，避免它被误当作可直接做 GPU candidate run 的完整 transaction。`common.load_data(..., source_snapshot=...)` 也在读取前拒绝 `validation` 和 `gap` split。原 path compatibility 流程仍保留供既有调用；本轮没有调用它或运行真实 fit。

文字流程：`开发 split provenance + NPZ -> bounded immutable snapshot -> protocol/hash/ID/shape/finite 校验 -> experiment.develop 的 fold/block/reference/risk 输入 -> 新目录保存 source-hash-bound development 结果 -> 未获准且未提供独立验证事务时 evaluate 停止`。snapshot synthetic fixture 的 source-file denominator=`2/2/0/0`、configuration denominator=`30/30/0/0`；在修改原路径后仍读捕获 bytes。fit/risk/optimizer 测试桩逐项断言收到的数组等于捕获 development bytes 经协议 fold/block 变换得到的输入，并检查 protocol；同时覆盖哈希传播、no-clobber 与封存 split 拒绝，不判断物理拟合数值。`tests/test_pion_source_snapshot_reader.py` **6 passed**，本轮 PR #5 checkout 全仓 CPU suite **251 passed**。

仍未接入 `candidate.py`、`axial.py`、`ranking.py` 的完整 production reader，snapshot-only 结果也没有 E-reference、anchor scalar map、score/anchor 独立性、`gamma_ps`/TV 或 common-bias `C` 收据；所以此接线仍是 development 输入路径，不是统计/物理 gate，也不证明物理 evaluator 已由同一 snapshot 派生。所有真实 Pion measurement/source denominator 本轮为 `0/0/0/0`，未读 E/gap/validation/shared holdout、缓存或 GPU；保持 `NOT_READY/UNCERTIFIED` 与 `physical_score=null`。此处提出的 development fit/risk summary 与 source-hash consistency 工作已由文末“development snapshot 拟合/风险摘要与产物 hash manifest”完成；下一阶段是独立 review 和获准 receipts，不把 snapshot-only development 输出接成默认 validation evaluator。

### 2026-11-26 immutable NPZ 解压预算预检

`SourceByteSnapshot` 的默认 64 MiB 限制只覆盖压缩文件字节数；Pion development NPZ 在 snapshot 模式中现会先调用 [`core/npz_safety.validate_npz_payload`](../../core/npz_safety.py)，再把同一 captured bytes 传给 `numpy.load`。预检拒绝重复/嵌套/非 `.npy` ZIP member、object dtype、NPY header 和成员长度不一致，以及超过 64 MiB 的解压总量，避免高压缩比 NPZ 绕过内存预算。

文字流程：`显式 development NPZ snapshot -> ZIP central-directory / NPY header 预检 -> 64 MiB uncompressed cap -> NumPy -> IDs/protocol/shape/finite 校验 -> development fit 输入`。source-integrity fixture 覆盖正常压缩、膨胀拒绝、伪造大 shape、object array 与重复成员；Pion source snapshot + bounded-risk contract 聚焦套件 **60 passed**，PR #5 全仓 CPU suite **256 passed**，包括 Pion reader 在 NumPy 解析前拒绝不一致 NPY 长度。它们全部是合成输入，真实 measurement source 分母仍为 `0/0/0/0`，sealed split 仍未读取。

这关闭的是 immutable development NPZ 的解压资源上限缺口，不会切换 path-based evaluator，也不证明 measurement 来源、E reference、anchor support、独立性、Markov gap/TV 或 common-bias `C`。高于预算的数据将来需要单独设计有界 streaming parser；当前仍保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 snapshot reader 代码版本绑定

新增的安全解析 helper 之前已被 `common.load_data(snapshot=...)` 调用，但 `TaskSpec.dependencies` 和 bundle `manifest.code` 没有记录它及字节捕获/bundle 构造代码。现在 Pion `TaskSpec` 与 bundle manifest 都计算并绑定 `spec.py`、`common.py`、`experiment.py`、`candidate.py`、`core/io.py`、`core/measurement.py`、`core/specs.py`、`core/source_integrity.py`、`core/npz_safety.py` 的 SHA-256；development frozen submission 也记录 TaskSpec 依赖指纹，`evaluate` 检查它，candidate 在导入 GPU/MPI/QUDA 前检查它。path compatibility 仍是独立旧路线，未因此被声明为 snapshot-safe。

文字流程：`Pion protocol + fit/risk source + spec/common/experiment/candidate + core schema/source-integrity/NPZ parser -> TaskSpec dependency map -> bundle/frozen submission fingerprints -> captured development bytes -> development-only bundle`。测试现检查安全 parser、snapshot capture、bundle builder 与 evaluator/runner source 的绑定，并核对冻结 TaskSpec 指纹；还验证错 hash 会在 candidate 导入 GPU/MPI/QUDA 前拒绝，以及 evaluate 在读取 measurement splits 前因 stale fingerprint 停止。Pion 全仓 CPU suite **257 passed**；该项是 source-version bookkeeping，真实 Pion measurement、E reference、anchor map 与 statistical receipts denominator 仍 `0/0/0/0`，不改变 `NOT_READY/UNCERTIFIED` 或 `physical_score=null`。

### 2026-11-26 Pion frozen fingerprint 闭合到统计 gate 与候选路径算符

继续审计 `TaskSpec.dependencies -> frozen submission -> evaluate/candidate` 的来源链时，发现上一轮虽然绑定了 immutable reader、`candidate.py` 与 core 文件解析层，但仍漏掉 candidate 真正可调用的 `path_kernel.py`、Pion `evidence_adapter.py` / `bounded_block_risk_contract.py` 及其 `bounded_block_risk_anchor_markov.py`，也漏掉改变权重合法性、证据门和 run-state 语义的 `core/candidates.py`、`core/evidence.py`、`core/receipts.py`、`core/state.py`。现将这些加入 Pion TaskSpec 与 path/snapshot bundle 的共同 code dependency map；这样 evaluate/candidate 已冻结的 `analysis_task_spec_sha256` 也会随 scoring gate 与路径算符源码变化而拒绝陈旧提交。

文字流程：`protocol + measurement reader + experiment/statistics + kernel/path-kernel + candidate validator + bounded-risk/evidence adapter + core gate/state/receipt -> TaskSpec dependency hashes -> bundle manifest + frozen fingerprint -> stale source => stop before further split/GPU reads`。`tests/test_pion_agent.py` 显式断言 gate、receipt、candidate 与 path-kernel 依赖确实列入 TaskSpec；PR #5 全仓 CPU suite **257 passed**，`git diff --check` 与 Python 编译检查通过。新增 SHA 只绑定本地代码版本，不代表 adapter 的方法正确或 receipt 真实有效；本轮未读任何 Pion measurement/reference/anchor bytes，物理 source denominator 仍 `0/0/0/0`，sealed split 仍关闭，`NOT_READY/UNCERTIFIED`、`physical_score=null` 不变。

仍未绑定的 `ranking.py`、`axial.py`、`plots.py` 属于另行调用的辅助/报告路径，不在当前 `experiment.evaluate` / `candidate.run_candidate` 主评分与门控调用链内；若未来将其中任一纳入正式 score 或 published diagnostic，应在其新入口形成独立 run receipt，并把相应源码与输出绑定，不能把本轮主链 fingerprint 说成覆盖了这些旁路。

### 2026-11-26 Pion bounded-risk fingerprint 补齐合同与公式的传递依赖

对本轮新增的 scoring/evidence 来源链再向下追一层后，发现 TaskSpec 已 hash `bounded_block_risk_contract.py` 与 anchor Markov helper，却没有绑定该 inspector 实际读取的 `bounded_block_risk_contract_v1.json`，也没有绑定 `bounded_block_risk_anchor_markov.py` 导入的 `bounded_block_risk_markov_gap.py`；固定 bounded score 的实现 `bounded_block_risk_score.py` 也未进入同一 fingerprint。现已把这四项加入 `_source_dependencies()`，因此 TaskSpec、development bundle manifest 和 frozen submission 的 `analysis_task_spec_sha256` 都会随合同字段、score map 或 Markov gap 公式变化而失效。

文字流程：`experiment/statistics + candidate/kernel + evidence adapter -> bounded-risk contract JSON/code -> fixed score + anchor bound -> pseudo-gap helper -> TaskSpec SHA-256 -> bundle/frozen fingerprint`。测试显式检查新增四项均进入依赖表；本次 PR #5 的 Pion 专项 suite **201 passed**，完整 CPU suite **257 passed**（2026-11-26），并覆盖 source map/frozen fingerprint。该扩展只关闭代码身份图的传递依赖缺项，不证明公式正确、合同获独立批准、anchor/score 独立或物理 receipts 有效；真实 Pion source denominator 仍 `0/0/0/0`，sealed data closed，状态保持 `NOT_READY/UNCERTIFIED` 与 `physical_score=null`。

### 2026-11-26 development snapshot 拟合/风险摘要与产物 hash manifest

依照上一节开出的 development-only 软件项，`experiment.develop(..., source_snapshot=...)` 现在在既有 `development_results.json`、`submission.json` 与 bootstrap 文件之外，生成 `development_diagnostic.json` 和配套 `README.md`。诊断把 provenance/measurement 两份 captured source hashes、解码后的 correlator array hash、configuration-ID hash、协议与 TaskSpec fingerprints、reference gate 摘要、development configuration/block counts、风险摘要分母及所有输出文件 SHA-256 放在同一报告中。新增 `verify_snapshot_development_artifacts` 会从同一 `SourceByteSnapshot` 重建 bundle 元数据，并交叉核对 frozen submission、reference summary、计数和所有输出 hash；开发入口在输出后立即调用。README 给出可复查文字流程，并明确 `OPEN_DEVELOPMENT_DIAGNOSTIC_NOT_CONFIRMATION`、`physical_score=null`。

文字流程：`2 captured D-development source files -> same-byte protocol/ID/shape/finite/NPZ-budget checks -> folded development blocks -> existing reference-fit/bootstrap + basis/mixture risk calculations -> source, array, ID and output hashes + denominators -> verifier: all byte identities agree or raise -> diagnostic only`。synthetic regression fixture 中 source files `2/2/0/0`、配置 `30/30/0/0`、block `6/6/0/0`、finite risk summary `4/4/0/0`；逐项重算并核验 manifest 中四个输出文件的哈希，另将 README 改写一字节验证 verifier 拒绝 stale artifact。捕获后改写输入路径仍以原 snapshot bytes 产生结果，且 output 不包含 validation NPZ；`tests/test_pion_source_snapshot_reader.py` **8 passed**，完整 PR #5 CPU suite **257 passed**。此流程只验证合成 development transaction 的 byte→array→summary 可追溯性，不认证来源授权、独立抽样、E-reference、anchor/common-bias 或物理依赖界；没有读取真实输入、validation/gap/holdout/confirmation 或 GPU。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

当前可用的本地 development-only 纯软件检查已包含 source/report verifier。下一阶段需要先有独立审阅和获准的 reference/anchor/dependence receipts，再设计物理 evaluator；不得把 snapshot-only development 输出接成默认 validation evaluator，也不得开启封存输入。

### 2026-11-26 PR #5 / PR #6 TaskSpec 兼容性复核

为检查 PR #6 新增的通用 `core/specs.py` 校验是否会破坏 PR #5 的 Pion 调用，本轮将 PR #5 当前 tracked HEAD 导出到临时目录，只用 PR #6 版本替换该目录中的 `core/specs.py`，随后运行完整 CPU suite：**257 passed**。原 PR #5 工作树和输入文件未改动，临时目录已清理。这验证当前 Pion TaskSpec 能通过 PR #6 的 split-range 非重叠校验及 Optimize operator-contract allowlist；它不是两个 PR 的实际合并，也不证明生产 evaluator 或物理门通过。

跨分支静态比对还确认 `core/evidence.py`、`core/receipts.py`、`core/source_integrity.py`、`core/npz_safety.py` 和对应 evidence/receipt tests 内容相同；`core/state.py` 的差异只改变相同状态转移集合的排版。`core/specs.py` 的剩余分叉是 PR #6 增加的范围校验和 Optimize 专属 contract 名称，Pion 兼容性已由上述 overlay suite 验证。此次没有读取任何 Pion measurement/reference/anchor bytes；`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data closed 不变。

### 2026-11-26 后续可做项复核：development 软件门已闭合，物理映射仍缺输入

复核当前 tracked tree 后，没有新的 Pion correlator、E-chain reference 或 anchor-chain receipts 可供安全接线；本轮不检查被忽略的 propagator cache，也不打开 E/gap/validation/shared-holdout/confirmation。可复用的无封存数据工作已包含 development-only immutable snapshot → NPZ 预检 → fit/risk summary → artifact-hash verifier，以及 reader/gate 的同字节检查；不应重复生成同一类 synthetic fixture 来伪造物理推进。

当前唯一有意义的下一步仍是拿到并独立审阅：(1) candidate-blind E-chain PP/A4P reference 和完整拟合/失败收据；(2) 每个 anchor state 可计算、固定支持域与协方差明确的 scalar map；(3) anchor/score chain 的身份、stationarity/burn-in、`gamma_ps` 或其他依赖界、TV 与独立性 receipts；(4) 将 anchor 目标连接到 `m*` 且可证明 `C/R≤0.01` 的 common-bias bridge。少任一项都不运行非线性区间映射或 physical evaluator，继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。PR #5 Pion 全仓 CPU suite 本轮重新运行 **257 passed**，只表示代码回归，不代表上述输入已有。

### 2026-11-26 Markov anchor 默认值与 common-bias 诊断同步修正

复核实现时发现，协议/adapter 已将 Markov pseudo-gap Bernstein 选作 anchor 主路，但 [`anchor_bias_feasibility_diagnostic.py`](anchor_bias_feasibility_diagnostic.py) 仍读取旧字段 `independent_stationary_units_required`，用 bounded-IID Hoeffding 半径计算；其 README 还把该数值说成当前默认值。这会让最新 common-bias 可行性结论与当前合同不一致。现将脚本切换为调用 [`markov_anchor_bound`](bounded_block_risk_anchor_markov.py)：`n_A=4000`、`gamma_A=0.20`、burn-in 8、`TV_A=0.001`、`alpha_A=0.01`，将 TV 从 anchor tail alpha 中扣除后使用 `alpha_stationary=0.009`；IID 半径只留在历史 2026-11-25 报告。

与之同步更新的 [F=3 Markov-anchor 敏感度图文](F3_markov_sensitivity_markov_anchor_v2/README.md) 仍为 `245/140/0/105` 公式情景、物理测量 `0/0/0/0`；[合同结构报告 v15](../../results/pion_projection/bounded_block_risk_contract_diagnostic_20261126_v15/README.md) 检查 19 个 fixture（6 结构有效、13 结构失败），并将 5 个物理 RunState stage 全部记为 `5/0/0/5` 弃权。二者都是 data-free/conditional artifacts，不是观测 coverage 或真实输入收据。

新报告 [`anchor_bias_feasibility_markov_anchor_20261126_v2`](../../results/pion_projection/anchor_bias_feasibility_markov_anchor_20261126_v2/README.md) 用 101 个确定性 `C/R∈[0,1]` 情景更新可行性图。计划随机半径为 `0.202040 R`，`C/R=0.01` 时最好情形 LCB=`0.187605`；即使假定 score 均值达到数学最大值 1，`C/R` 也必须 `<0.078803` 才可能越过 `0.05` 门。仅由共同支持 `[0.1,3.0]` 得到的平凡界 `C/R<=1` 时，最好情形 LCB=`-1.792395`。公式分母 `101/101/0/0`；物理输入 `1/0/0/1`，`physical_score=null`。

文字流程：`冻结 Markov anchor defaults -> 用 corrected pseudo-gap helper 算单一 shared anchor 区间（TV 只消耗 alpha） -> 加入候选 common-bias C -> 反解 threshold 可行上限并作图 -> 查缺 scalar map / target bridge / receipts -> physical gate ABSTAIN`。专项用例 **3 passed**；PR #5 当前完整 CPU suite **258 passed**。该修正只关闭了规划诊断沿用 IID 公式的实现错误；anchor 标量映射、独立 E reference、anchor/score 链 gap/TV/独立性与 `C/R<=0.01` 证明仍缺，继续保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed、不运行 GPU/QUDA。

### 2026-11-26 候选 anchor 标量图与两态谱污染门

为推进“每个 anchor state 必须产生一个固定有界标量”这一软件/方法缺口，新增 [`anchor_scalar_map_bias_diagnostic.py`](anchor_scalar_map_bias_diagnostic.py) 和[图文报告包](anchor_scalar_map_bias_20261126_v1/README.md)。候选 map 选用每个预声明 anchor block 的零动量 folded-PP cosh 有效质量

```text
m_eff(4) = acosh((C_fold(3)+C_fold(5))/(2 C_fold(4))),  T=16
```

当 denominator/argument 非法、非有限或结果不在 `[0.1,3.0] a_t m_pi` 时整个 anchor receipt 拒绝；不 clipping、不删除 block。这个 map 是候选而非被接受的物理 estimator。

诊断对正两态谱 `C(t)=A0[e^(-m0 t)+e^(-m0(16-t))]+A1[e^(-m1 t)+e^(-m1(16-t))]` 扫描 `m0={0.1,0.25,0.5,1,2}`、90 个 gap 和 81 个 `A1/A0` 值，共 `27,945` 个满足支持域的确定性谱 cell；`19,115/27,945` 在**无统计噪声的 ensemble-mean correlator map**上满足建议 `C<=0.029=0.01R`。以 `m0=0.5` 为例，gap=`0.05/0.10/0.25/0.50/1.00` 时允许的 `A1/A0` 上限约为 `1.61/0.56/0.28/0.29/0.72`。阈值对 gap 并非单调，因为 map 固定在 `t=4`，激发态随时间的指数压低也改变。总图白线是 `m_eff(4)-m0=0.029`；橙虚线是 gap=`0.029`。图显示不少谱区域要求较小的激发 overlap，但也有大 gap 时 `t=4` 的指数抑制允许较大 overlap。

**不能据此填入 `C`。**本扫描计算的是先求 ensemble-mean correlator 再取非线性 `m_eff`，而 anchor Markov 界约束的是 block scalar 的均值；`E[m_eff(C_block)]` 与 `m_eff(E[C_block])` 不相等。报告还没有有限样本噪声、thermal/model mismatch、PP 与 candidate-blind joint PP/A4P target 差异或 block-chain coverage。因此 `C<=0.029` 必须另有独立的 overlap/gap 与 map-to-joint-fit bias receipt；采样 min/max 或本图通过的合成 cell 都不能替代它。现有 Markov anchor 数值仍是条件计划，物理 anchor receipt `0/0/0/1`，Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

文字流程：`固定 blockwise folded-PP map -> 正两态谱上扫描 gap/overlap -> 图示满足 C<=0.029 的谱域 -> 加入 blockwise 非线性偏差、统计噪声和 joint-fit target 差异 -> 需要独立 bias/support receipt -> 缺失则 ABSTAIN`。执行命令：`python -m tasks.pion_projection.anchor_scalar_map_bias_diagnostic --output NEW_DIRECTORY`。下一位执行者应先由独立 reviewer 判断该候选 map 是否可作为 anchor；若认可，再从获准且未封存的独立 anchor/E inputs 估计并界定 `E[m_eff(C_block)]-m*`，报告 block 标量直方图、chain trace/依赖诊断、逐块无效数及 bias envelope。若不能证明 `C<=0.029` 或固定 support，则拒绝该 map，不继续加合成网格；不读取 sealed split、不启动 GPU/QUDA。

### 2026-11-26 候选 map reader 与无 clipping 规则一致性

新增 [`anchor_scalar_reader.py`](anchor_scalar_reader.py)，从 captured manifest、`protocol.json` 和 correlator NPZ bytes 对每个 anchor 配置计算固定 `T=16` folded-PP `m_eff(4)`，要求 manifest 的 protocol hash 与同 snapshot 的 protocol bytes 一致，并校验 `S16T16`、`kappa=0.14`、chain/split、升序 ID、state/hash/axis/schema；函数源 hash 与 map identity/hash 分开记录。`[0.1,3.0]` 之外、分母非正或 cosh argument `<1` 的状态均计 `failed`，完整留在分母；不 clipping、不删除、不取复数实部。图文 fixture 报告见[reader diagnostic](anchor_scalar_reader_cpu_20261126_v1/README.md)：单 cosh `m=0.5` 得 `0.5`；12 状态正例加一常数无效序列为 `12/11/1/0`，20 个正例为 `20/20/0/0`；定向测试 **7 passed**。`TaskSpec.dependencies` 现也包含 reader 源码 hash。

同轮发现早先的解析偏差脚本在 cosh argument 比 1 小最多 `1e-12` 时用 `max(1,arg)` 做了数值夹取，和“无 clipping”协议文字不一致。现已严格改为 `arg<1` 即拒绝，并从原脚本在新目录重建[解析敏感度报告 v2](anchor_scalar_map_bias_20261126_v2/README.md)；`27,945` 个谱格及 `19,115` 个通过候选 `C<=0.029` 的结果不变，代码和产物哈希属于 v2 快照，历史 v1 保留原样。

文字流程：`hash-bound anchor snapshot -> strict raw schema/ID checks -> per-state fold/map -> valid/failed full denominator -> diagnostic only`。这项只关闭候选 map 的 CPU reader 和 clipping 不一致，不能证明 `E[m_eff(X)]` 与 global PP/A4P `m*` 的偏差 `<=0.029`、支持域对所有链状态成立、anchor/score 独立，或 gap/TV 收据有效。本次 PR #5 全仓 CPU suite **265 passed**；真实 anchor 输入分母仍 `0/0/0/0`。候选 map 和 common-bias receipt 继续等待独立审阅与授权。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，封存 split closed，不运行 GPU/QUDA。

### 2026-11-27 common-bias receipt 与 source snapshot 的一致性诊断

发现 adapter 虽核对 source-file hashes，却仍允许调用方单独传入 `common_bias_bound_over_R`；receipt 内的 `C/R`、目标 reference、anchor map 与 envelope review scope 没有绑定到同一份 captured bytes。现已在 source-bytes 路径中，让 adapter 和 bundle gate 共用相同的 `SourceByteSnapshot`：先按 gate 的 required hash map 重算完整来源分母，只有 `anchor::common_bias_receipt` 字节通过 hash 核验时才解析；随后严格拒绝重复 JSON key、非有限 JSON token、未知/缺失字段，并比对 `reviewed_claim`、map ID/hash、`RunState` 中已验证 reference-stage evidence hash、review scope、`abs(E[anchor_scalar_map]-m_star)/R` quantity、固定 `[0.1,3.0]` 支持区间，以及 receipt 的有限非负 `bound_over_R` 与调用值（绝对容差 `1e-15`）。

文字流程：`score/anchor immutable snapshots -> 按 required hashes 核实 source-file 分母 -> 从同一 anchor snapshot 读取 common-bias JSON -> 绑定 map/reference/review/support/C/R -> 字段或字节不符即 ABSTAIN -> 全部内部链接相符最多 DRAFT`。返回诊断分开记录两个分母：完整合成 bundle 的 source files 为 `16/16/0/0`；receipt 内部一致性正例为 `1/1/0/0`，C/R 错配、reference 错绑和重复键负例各为 `1/0/1/0`；若来源文件本身哈希不符，则留在 source-byte 层（既有负例 `16/15/1/0`），不会把坏字节误计为语义收据失败。`tests/test_pion_evidence_adapter.py` **14 passed**；PR #5 全仓 CPU suite **268 passed**，`git diff --check` 通过。

`authority=not_authenticated` 是刻意保留的边界：`internally_consistent_claim` 只表示同一份哈希绑定 bytes 的字段互相吻合，不认证 reviewer 身份/授权，不证明 `C/R<=0.01`，也不提供 anchor support、E-chain reference、chain gap/TV 或 score-anchor 独立性的物理证据。当前真实 source 与物理 receipt 分母仍 `0/0/0/0`，未读 sealed inputs、未运行 GPU/QUDA，RunState 仍只能到 `draft`，外层结论维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

下一位实现者不要重复 synthetic schema/hash 网格。若仅有 CPU 软件工作，可审查 `evidence_adapter.py` 的 receipt 到 TaskSpec/code fingerprint 传递依赖以及 source-root/snapshot 两入口是否保持相同 abstention 语义；更进一步的 anchor 校准只能在取得**获准且未封存**的 candidate-blind reference、anchor-chain scalar、review/independence 和 `C/R` 论证后进行。随后需输出 block scalar 分布/trace、有效与失败完整分母、dependence/coverage 诊断和 `E[m_eff(C_block)]-m*` bias envelope；若缺少物理 source 或授权，不执行测量并继续标注 `NOT_READY/UNCERTIFIED`。

### 2026-11-27 Pion TaskSpec 与两种 source-byte 入口自审

按上项完成一次静态调用链审查。`spec._source_dependencies()` 把 development reader、candidate/evaluator、score 与 anchor map、bounded-risk 合同及 Markov helper、NPZ/source-byte parser、receipt/evidence gate 和 RunState 纳入 `TaskSpec.dependencies`；`bundle_for_development_snapshot()` 将该指纹写入 manifest 与冻结 submission。随后 `experiment.evaluate()` 在读取 validation arrays 前比较冻结 TaskSpec；`candidate.run_candidate()` 在导入 CuPy/MPI/PyQUDA 前做同一指纹核验。当前列出的直接代码依赖在这条冻结链上闭合，未发现新的遗漏模块。

source-root 入口先按明示 hash/path 捕获每个 route 的 bytes，之后把捕获的 `SourceByteSnapshot` 同时交给 common-bias claim reader 和原子 bundle gate；snapshot 入口直接交付同一种 snapshot。对 hash mismatch、缺项、非法 map 或 receipt 内部链接不一致，两路都不能把 `statistical` 推过 `abstained`，且均保持 `physical_score=null`。错误类别/诊断文字会因失败发生在参数预检、byte capture 或 receipt parse 而不同；“终态相同”不代表所有返回 JSON 逐字段相同。有效 bytes 也至多进入 `draft`，不会认证授权、reviewer 身份、链独立性或 `C/R` 的物理正确性。

文字流程：`protocol + TaskSpec dependency hashes -> development bundle/frozen fingerprint -> evaluate/candidate stale-source preflight -> score/anchor source-root capture OR pre-captured snapshots -> same snapshot common-bias parse + atomic evidence gate -> draft or abstain; physical_score=null`。本项是源码级自审，不是独立 reviewer，也没有新增或重跑测试；结论只覆盖当前 tracked implementation。后续不再扩充同类 schema/hash 夹具。Pion 的唯一实质剩余项仍是获准且未封存的 candidate-blind E-reference、anchor scalar/map/support、score/anchor dependence 与独立性 receipts、可审的 `C/R` bias bridge 以及独立物理/统计 review；缺任一项就保持 `NOT_READY/UNCERTIFIED`、sealed inputs closed，不运行 GPU/QUDA。

### 2026-11-27 Pion path reader 的 NPZ 资源上限

跨任务盘点发现 snapshot 形式的 Pion NPZ reader 已调用 `core.npz_safety`，但兼容用的 path 形式仍直接把路径传给 `numpy.load`。现在 path reader 对同一份捕获字节先执行 64 MiB 压缩文件上限，再运行共享 NPZ header/解压大小预检，并只从该字节缓冲读取，避免完整读入超限压缩包或在检查后重开文件。TaskSpec 已包含 `common.py` 与 `core/npz_safety.py` 指纹，因此此行为变化会使旧冻结 submission 失效。

文字流程：`path -> bounded one-pass bytes (<=64 MiB) -> NPZ expanded-size/header preflight -> numpy.load(BytesIO(captured bytes)) -> IDs/protocol/shape/finite checks`。两个定向回归分别验证预算前置与 NPZ 预检先于 `numpy.load`；`tests/test_pion_agent.py tests/test_pion_source_snapshot_reader.py` **13 passed**。共享预检器另把不支持压缩、加密成员及损坏 DEFLATE 的 ZIP 解码异常规范为 `ValueError`，使各 task reader 能走统一的 fail-closed/abstain 路径；source snapshot 在剩余额度内按块读取，超限时只额外读取 1 字节用于判定且不保留超限 payload；`tests/test_source_integrity.py` **17 passed**。提交后复跑整仓 CPU suite，**274 passed in 3.88 s**。这只关闭 parser 资源和错误类型边界；path 兼容入口仍需服从各自 split/授权规则，不能由此打开 sealed data 或升级 evidence。未读物理文件、不运行 GPU/QUDA，Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-27 source-root 与预捕获 snapshot 的 common-bias 弃权一致性

将上一轮只做过静态调用链核对的入口等价问题补成了回归测试：同一份完整 source bytes 和同一份 `common_bias_receipt` 均分别经 source-root 路径捕获、或显式预捕获 `SourceByteSnapshot` 后送入 adapter。收据声明 `C/R=0.005`，调用方输入 `C/R=0.01`；两路均返回 `ABSTAIN_PION_COMMON_BIAS_RECEIPT`，source-file 分母都是 `16/16/0/0`，receipt-claim 分母都是 `1/0/1/0`，RunState 的 statistical stage 都保持 `abstained`，`physical_score=null`。

文字流程：`相同 manifest/map/receipt 文件 -> source-root capture 或 pre-captured snapshot -> 同一 receipt parser 与原子 gate -> 同样识别 C/R 错配 -> source P/V/F/A=16/16/0/0；claim P/V/F/A=1/0/1/0 -> ABSTAIN`。`tests/test_pion_evidence_adapter.py` **15 passed**。这只验证该项语义负例的两入口一致性，不证明所有异常类别逐字段相同，也不认证 receipt authority、真实 `C/R` 上界或 anchor/score 独立性；没有读取物理输入或 sealed split，不运行 GPU/QUDA，Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-28 候选 `m_eff(4)` anchor map 的精确不可识别性反例

为检验上一版 reader 所用 scalar 是否可能仅凭 frozen support 推出 common-bias `C`，新增 [`anchor_scalar_nonidentifiability.py`](anchor_scalar_nonidentifiability.py)、[解析报告](anchor_scalar_nonidentifiability_20261128_v1/README.md)及[双面板图](anchor_scalar_nonidentifiability_20261128_v1/nonidentifiability.png)。这不是新 ensemble/sampling 网格：只使用 `T=16` 的正双态周期 PP 精确公式。对 `K(m,t)=exp(-mt)+exp(-m(16-t))` 有 `K(m,3)+K(m,5)=2 cosh(m)K(m,4)`，故混合谱的 `cosh(m_eff(4))` 是基态与激发态 `cosh(m)` 按其 `t=4` correlator contribution 加权的平均。固定 map output `0.50`、激发态 `m1=1.20`，可分别取 `(m0,A1/A0)=(0.15,14.780684)` 与 `(0.45,0.744802)`；两者振幅均为正有限，现有 `anchor_scalar_reader.anchor_scalar` 对两个不同 correlator 都准确返回 `0.50`。

在这一**有利子模型**中把目标 joint-fit mass 取为确切 PP ground mass `m*=m0`。同一 scalar input 下，两个合法目标质量相差 `0.30`，所以任何仅依赖 `m_eff(4)` 的确定性修正，对两者的最坏绝对误差至少为 `0.15`（triangle-inequality/minimax）。当前 `R=2.9`、`C/R<=0.01` 只容许 `C<=0.029`，故该 map 在未限制 ground/excited gap 或 overlap 的模型类上不可能满足该 bias 目标；其 minimax `C/R` 下限是 `0.051724`。两个 `m_eff` 与两个 ground mass 都在 `[0.1,3.0]` 内，因此仅靠现有 support gate 无法排除此反例。分析分母 `2/2/0/0`；anchor physical input `0/0/0/0`；gate `1/0/0/1`；新增定向测试 **4 passed**，`py_compile`、完整图像目视检查、`9/9` artifact hash 与 `3/3` source hash 核验通过。

文字流程：`固定 m_eff(4)=0.50 -> 解析求出两个正 overlap 双态谱 -> 调实际 reader 验证相同输出 -> 目标 ground mass 分离 0.30 -> minimax 误差至少 0.15 > 0.029 -> 拒绝仅凭 map/support 声称 C/R<=0.01 -> anchor gate 保持 ABSTAIN`。这是一条方法类 no-go 结果，不证明真实 ensemble 包含这两个谱，也不是独立 reviewer 的签署或物理偏差测量。

**后续决策：**不再把现有 `m_eff(4)` reader 直接送入 anchor gate，也不继续对同一标量做更多无约束 synthetic grid。独立 reviewer 应审阅上述代数和 target-identification 前提；后续要么由获准、candidate-blind inputs 及独立谱/overlap receipts 限制 admissible 模型类并重新证明 `C/R<=0.01`，要么设计使用多个预声明时间/通道特征的 per-state map，再证明其固定支持、失败口径及对冻结 joint PP/A4P `m*` 的统一 bias envelope。没有这些输入前，物理 anchor 与 common-bias bridge 仍不成立，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed splits closed，不启动 GPU/QUDA。

### 2026-11-28 为 scalar anchor 恢复可识别性所需的谱污染上界

在上一节反例之后，补上一个**条件式、可证伪的充分条件**，用来明确将来需要哪种额外谱收据，而不是继续扫描 overlap。对正谱周期模型

```text
C(t) = Σ_n A_n K(m_n,t),   K(m,t)=exp(-m t)+exp(-m(16-t)),   A_n≥0
f_4 = Σ_{n>0} A_n K(m_n,4) / C(4)
```

利用 `K(m,3)+K(m,5)=2 cosh(m) K(m,4)` 可得 `cosh(m_eff(4))=Σ_n w_n cosh(m_n)`，其中 `w_n=A_n K(m_n,4)/C(4)`。若**每一个供 anchor map 评分的独立单位**都具有该正谱表示，且事前有 `0.1≤m_0≤m_n≤3.0`、激发贡献比例 `f_4≤f_max` 的统一证明，则由均值定理

```text
0 ≤ m_eff(4)-m_0
  ≤ f_4 [cosh(3.0)-cosh(0.1)] / sinh(0.1).
```

取 `R=2.9`、总 common-bias 预算 `C=0.01R=0.029`，如果暂时把**全部** `0.029` 都给这一项谱污染（尚未给 block-map 与 candidate-blind joint-fit `m*` 的差异预留误差），就必须有 `f_4≤3.20528×10^-4`。若为 map-to-`m*` bridge 留一半预算，谱项只可用 `C_spec=0.0145`，对应 `f_4≤1.60264×10^-4`。完整 common-bias 还必须将谱污染、block scalar 到 ensemble/joint fit 的桥、reference-fit uncertainty 等各项相加，并验证总和 `≤0.029`；不能把任一分量单独过线当作整条桥通过。

这个界是充分条件且可能很保守；它没有从 `[0.1,3.0]` 输出支持推出任何 overlap，也没有给真实 correlator 估计 `f_4`。关键难点是格点路径积分平均相关函数可有正谱分解，不表示每个 gauge configuration/block 的 PP correlator 本身也有正振幅谱；而 Markov anchor 界覆盖的是 **block scalar 的均值**，一般不等于 `m_eff(E[C_block])`。因此只有 per-unit 正谱/支持/`f_4` 收据加单独的 map-to-`m*` 统一桥，或另一个直接针对 `E[m_eff(C_block)]-m*` 的证明，才能使用此上界。当前不存在这些输入，不能把数值门槛写进 contract 的已验证字段。

文字流程：`逐 anchor unit 的正谱/质量上界 -> 同一 unit 的 t=4 激发权重上界 -> 传播成 |m_eff−m0| 上界 -> 分配 C_spec -> 另证 E[m0 或 map]-m* 与 reference uncertainty -> 各项误差相加 ≤0.029 才进入 anchor receipt；缺任一环则 ABSTAIN`。

下一位实现者应优先审阅此不等式是否对应项目 `C_fold` 和 map 的实际 cosh convention；若通过，再决定能否从**获准且未封存**的 block correlator 提供 per-unit positivity/weight receipts。若只有 ensemble-mean correlator，应停止这条 Markov scalar 路线并转为多时间/PP+A4P joint feature map 或直接的 common-bias bridge。该解析充分条件是 data-free 公式诊断，不是覆盖测试、统计独立性、真实谱污染或独立审阅；当前 anchor map 仍未认证，物理分母保持 `0/0/0/0`，`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 四时间 feature 对已知 scalar 碰撞对的区分诊断

新增 [`anchor_scalar_multitime_diagnostic.py`](anchor_scalar_multitime_diagnostic.py) 与[图文报告](anchor_scalar_multitime_20261128_v1/README.md)，重用上一节 `m_eff(4)=0.50` 的两个正两态周期 PP 谱，不读物理/封存输入。预先选取 `x=(C_fold(2),C_fold(3),C_fold(5),C_fold(6))/C_fold(4)`；ground mass `0.15` 与 `0.45` 的特征分别为 `[2.637299,1.416397,0.838855,0.766758]` 与 `[2.705231,1.605447,0.649805,0.448293]`，`L2=0.421325`、`L∞=0.318465`，而原 scalar 差仍只有 `7.8e-16`。若两向量各自有确定性 L2 误差上界 `epsilon` 且 `2epsilon<0.421325`，这**一对**特征球不相交；报告没有给出任何物理测量噪声界。

![四时间特征区分该具体谱对](anchor_scalar_multitime_20261128_v1/multitime_separation.png)

文字流程：`重用两个 scalar-collision spectra -> T=16 folding -> 按 t=4 归一化四个时间特征 -> 比较向量间距 -> 此谱对可分、物理 anchor gate 仍弃权`。合成谱/特征向量分母各 `2/2/0/0`，物理 anchor 输入 `0/0/0/0`，物理 gate `1/0/0/1`；`py_compile`、脚本运行与 `10/10` artifact、`3/3` source hash 校验通过。该结果仅排除“所有多时间特征都不能区分这一个 scalar 反例”的说法，绝不证明全局识别；下一节的正多态 alias 已构造出另一个 ground mass 不同、四时间向量仍重合的谱对。

### 2026-11-27 正谱多时间 alias：四个时间特征仍不识别 ground mass

前一项多时间敏感度只证明给定的那一对 `m_eff(4)` 反例被特征向量分开；为检验更强的主张，新增 [`anchor_multitime_alias_diagnostic.py`](anchor_multitime_alias_diagnostic.py) 与[图文报告](anchor_multitime_alias_20261127_v1/README.md)。在 `T=16` 周期正谱核 `K(m,t)=exp(-mt)+exp(-m(16-t))` 下，第一组质量为 `[0.15,0.60,0.90,1.20]`，其 `C_fold(4)` 正贡献权重为 `[0.03,0.97/3,0.97/3,0.97/3]`；解一个“权重和为 1 + 四个时间比值相等”的五维线性系统，得到全正的第二组谱 `[0.45,0.70,1.00,1.30,1.50]`。把权重换成振幅 `A_i=w_i/K(m_i,4)` 后，两组谱均满足当前 `[0.1,3.0]` mass support，且所有振幅有限、严格为正。

两组不同 ground mass（`0.15` 与 `0.45`）的 `C_fold(t)/C_fold(4)` 在 `t={2,3,5,6}` 最大差为 `1.78e-15`，生产 `anchor_scalar` 都返回 `m_eff(4)=0.9280506385`（差 `3.33e-16`）。这构成**对该四时间 map 的正谱非全局识别反例**：仅凭正振幅周期谱与 `[0.1,3.0]` 支持，既不能从单个 `m_eff(4)`，也不能从这个四维时间特征推出 ground mass。它不是物理 ensemble 测量，不说明真实谱包含这些态；也不排除在独立证明的态数、能隙、overlap/振幅约束下建立另一个受限 anchor estimator。

![两组正谱的四时间特征重合、ground mass 不同](anchor_multitime_alias_20261127_v1/multitime_alias.png)

文字数据流：`指定第一组正谱的 t=4 权重 -> 构造目标四时间比值 -> 解第二组谱的五个正权重 -> 检查振幅/支持及 frozen reader -> 特征残差与标量碰撞均在浮点容差内 -> anchor 认证门继续 ABSTAIN`。两组合成谱与特征分母均 `2/2/0/0`，真实 anchor 输入 `0/0/0/0`，物理 gate `1/0/0/1`；脚本 `py_compile` 与运行成功，报告含源快照/协议/CSV/图，artifact hashes `11/11`、source hashes `4/4` 均经 SHA-256 复核；新增 `tests/test_pion_anchor_multitime_alias.py` **3 passed**（覆盖正振幅/质量支持、四时间与 scalar 碰撞、报告哈希/弃权分母及 no-clobber）。下一步不要继续无约束时间点网格；应先明确可验证的谱类限制（态数、gap、overlap/support）并证明四时间 map 对该受限类的 worst-case bias，或放弃 per-state correlator Markov 均值映射，改为直接校准 candidate-blind joint PP/A4P `m*` 的 common-bias envelope。任何新校准需有噪声、拟合失败及链依赖压力场景和独立 panel；没有获准且未封存的 reference/anchor bytes 与独立 review 时，Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、不访问 sealed split、不跑 GPU/QUDA。

### 2026-11-28 alias 报告的源码依赖闭合补充

只读 AST/import-closure 审计发现，alias 诊断经 `anchor_scalar_reader.py` 导入 `core.npz_safety` 与 `core.source_integrity`，但报告的 `SOURCE_PATHS` 原先只 hash 了任务脚本、reader 和两个前序公式诊断。虽然当前 alias 只调用折叠和标量公式，不读取 NPZ；把共享模块加入来源快照后，报告对整个 reader 模块的 Python import 身份也闭合，不会把模块级导入依赖留在清单之外。现已增加 `core_npz_safety.py` 与 `core_source_integrity.py` 两个源码项，并让回归测试核对未来生成报告中的 source hashes 与快照；临时测试报告 source files=`6/6/0/0`，artifact manifest `13/13` 全匹配，`tests/test_pion_anchor_multitime_alias.py` **3 passed**。

文字流程：`alias entrypoint -> anchor_scalar_reader -> npz_safety/source_integrity imports -> 6 个源码项逐项哈希并随报告留存 -> 临时 artifact manifest 逐项复核`。已保存的 `anchor_multitime_alias_20261127_v1` 是历史冻结报告，仍保留原 `4/4` source 与 `11/11` artifact hashes；本次没有重跑或改写它，也没有改变 alias/no-go 的数值。此项只修复未来报告的来源闭合；物理 anchor inputs 仍 `0/0/0/0`，物理 gate `1/0/0/1`，不升级 `NOT_READY/UNCERTIFIED` 或 `physical_score=null`。后续仍不得扩展同一无约束合成谱网格，须等可审的谱类限制或获准、candidate-blind reference/anchor receipts 与 bias bridge。

### 2026-11-27 四时间 anchor 特征上的 minimax score 下限

把已有的[四时间正谱 alias](anchor_multitime_alias_20261127_v1/README.md)转成直接的打分结论：同一特征向量 `x=(C_fold(2),C_fold(3),C_fold(5),C_fold(6))/C_fold(4)` 可由 ground mass `m_0=0.15` 和 `m_0=0.45` 两组合法正周期谱精确产生，`m_*` 仍按当前有利子模型取 `m_0`。因此，任何只读取 `x` 的确定性点值 estimator `g(x)` 对这两个目标质量至少有一个误差不小于两者距离的一半：

```text
max(|g(x)-0.15|, |g(x)-0.45|) >= 0.30/2 = 0.15 a_t m_pi
0.15 / 2.9 = 0.051724 > C/R target 0.01
```

这把 minimax 下限从原 scalar map 推广到**该四时间特征映射**：把公式换成任意 deterministic correction、非线性回归或模型权重都无法从相同 `x` 分辨这两种目标。它不是说真实 ensemble 取到这两组谱，而是说明当前无额外谱限制的模型类上，四时间点也不能提供 `C/R<=0.01` 的统一 point-score 保证。

更诚实的稳健报告可改为部分识别集合 `M(x)={m_*: 存在满足 support/正谱条件且产生 x 的谱}`，再对 `m_*∈M(x)` 给 risk/排序上下界；本碰撞至少要求该集合直径 `>=0.30 a_t m_pi`，所以单值公共偏差半径仍至少 `0.15`，已高于预算 `0.029`。集合值输出可展示不确定性和“排序对所有可行 anchor 是否不变”，但不能伪装成已通过的标量 physical score。若要继续缩窄集合，必须引入经独立证明的态数/gap/overlap 限制或新的 candidate-blind PP/A4P reference bridge；不再增加同类无约束谱构造。

文字流程：`已存四时间特征 x -> admissible M(x) 至少含 0.15 与 0.45 -> diam(M)>=0.30 -> 点值 minimax 误差>=0.15 -> C/R 下限 0.051724 超过 0.01 -> 物理 anchor 继续 ABSTAIN；可选输出 M(x) 的风险/排序区间`。该推论仅重用已封存的合成代数报告，没有读数据或重跑脚本；仍需独立 reviewer 审核 target-identification 前提，并在获准输入上验证任何集合值 risk reducer。`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed inputs closed 不变。

### 2026-11-28 anchor scalar 的共同振幅数值稳定性

审计固定 `m_eff(4)` reader 时发现一个纯数值实现缺口：数学映射在 `C(t) -> a C(t)`（`a>0`）下不变，但直接计算 `0.5*(C(t)+C(T-t))` 会让两个有限大反射项先溢出，随后 `(C3+C5)/(2*C4)` 也可能出现 `inf/inf`。现将同号反射均值改为差值形式、异号用求和形式，并先对 `(C3,C4,C5)` 作共同缩放再求 cosh 比值；显式负/非有限/超支持检查与 map 定义保持不变。

文字诊断：`周期 cosh row, m=0.2 -> 整体振幅 a -> safe reflection fold -> common-scale ratio -> m_eff(4)`；`a=1e308` 覆盖反射相加与分子/分母溢出边界，`a=1e-320` 记录 subnormal 输入本身有限精度下的误差容限。定向测试 **21 passed**，随后当前 PR #5 worktree 的完整 `python -m pytest -q tests` **284 passed in 4.14 s**，`git diff --check` 通过。此项只修复同一标量 map 的浮点评估，不缩小 minimax alias 集合、不提供 `C/R` bias 界、不验证 anchor-chain Markov/独立性或 target bridge；既有冻结诊断报告未重生成，避免改写其 source/artifact hashes。真实 score/anchor/reference 输入仍 `0/0/0/0`，`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed split closed 不变。

### 2026-11-28 ensemble PP mean box 的集合值 ground-mass 传播候选

为避免把“逐配置 `m_eff(4)` 的链均值”误当成“ensemble PP correlator 的谱有效质量”，新增 [`anchor_spectral_interval.py`](anchor_spectral_interval.py)。它接收同一 anchor-chain 固定 folded-PP vector 的 `C̄3,C̄4,C̄5` **同时置信盒**，不读取文件也不自行声称该置信盒已覆盖；要求 `C̄4` 下界严格为正，并在 log-space 计算

```text
log r_upper = log(C̄3_upper + C̄5_upper) - log(2 C̄4_lower)
m_eff,upper = acosh(r_upper)
M_ground = [0, m_eff,upper]
```

理由是正的周期 cosh 谱 `C̄(t)=Σ_n a_n cosh(E_n(8-t))` 满足
`(C̄3+C̄5)/(2 C̄4)=Σ_n w_n cosh(E_n)/Σ_n w_n`，其中 `w_n=a_n cosh(4E_n)>0`；所以 ground energy `E_0` 不超过该有效质量。这里的识别集下界只使用能量非负，不把 per-configuration scalar 的 support `[0.1,3.0]` 偷换为谱上界。输出 midpoint minimax radius 只对“目标确为同一 ensemble PP correlator 的 ground mass”这个条件命题成立；到独立 E-chain PP/A4P `m_star` 的 bridge 未审时，`common_bias_bound_C=null`、`physical_score=null`。

文字诊断：`同一 immutable anchor snapshot -> 每配置固定 folded-PP (C3,C4,C5) feature -> 外部证明的 supports + Markov vector mean box -> 正谱 ratio 上端 -> 集合 [0,m_eff,upper] -> 只有 bridge 通过后才传播到 bounded-risk/ranking`。传播器已接上既有 `markov_anchor_mean_box` 输出，并要求调用方冻结 `(C_fold_3,C_fold_4,C_fold_5)` 顺序；这仍不审验原始 feature 构造、support receipt 或 chain coverage。精确两态正谱 fixture 取 `E0=0.15`、`E1=0.9`、正振幅使 `m_eff(4)=0.42`，得到 `M_ground=[0,0.42]`，midpoint 最坏半径 `0.21/(R=2.9)=0.072414>0.01`；它展示该稳健集合虽然覆盖真 ground mass，却比当前偏差预算宽，不能升级为物理 score。大/小共同振幅和无可行正谱 mean box 也有负控。专项测试 **25 passed**；随后当前 PR #5 worktree 完整 `python -m pytest -q tests` **289 passed in 3.83 s**，`git diff --check` 通过。以上只验证解析传播和 exact toy，不验证 Markov mean-box 覆盖或物理谱假设；feature 的有限支持、真实 `gamma_ps`/TV 收据、同一 ensemble 约定与 E-reference target bridge 仍未完成，Pion 继续 `NOT_READY/UNCERTIFIED`、sealed inputs closed。

### 2026-11-28 集合值区间接入开放 immutable snapshot

为使上述集合值方案不再要求调用者手工复制均值，扩展 [`anchor_scalar_reader.py`](anchor_scalar_reader.py)：默认 per-state scalar API 不变；可选 `include_feature_vector=True` 时，另返回按冻结顺序 `(C_fold_3,C_fold_4,C_fold_5)` 排列的每配置原始 PP feature matrix。其 `feature_denominator` 与旧 scalar-map denominator 分开：比如一个完整、有限的常数 correlator 行会因 `m_eff(4)=0` 落在旧 map 的 `[0.1,3.0]` 外而 scalar-fail，但它仍是一个可输入 Markov vector reducer 的完整有限特征行；后续是否满足外部预先冻结的 feature supports 仍由 Markov helper 检查。

新增 `read_anchor_ground_mass_interval_snapshot(...)`：只接收 `SourceByteSnapshot`，底层 reader 继续拒绝 sealed/confirmation split，并把 captured manifest、protocol、NPZ 三个 SHA-256 带回结果。调用方必须显式提供 feature supports、`gamma_ps_lower`、`alpha_anchor`、initial-law TV、burn-in/start mode 与 `R`；函数不把这些数字当成已验证收据。先按同一固定 anchor chain 对三维 PP vector 构造条件 simultaneous Markov mean box，再应用正周期谱关系返回同一 ensemble PP ground-mass identified set；该接口仍不把它桥接成独立 E-chain joint PP/A4P `m_star`。

文字诊断：`immutable open snapshot -> 验 manifest/protocol/NPZ bytes 与 state IDs -> 生成 C3/C4/C5 feature rows（scalar map 与 raw-feature 分母分别记账） -> 检查预声明有限 supports -> conditional Markov vector box -> positivity 要求 C4 下界>0 -> ground-mass set -> target bridge 未审则保持 PARTIAL/ABSTAIN`。合成单态 fixture 的 4,000 行只用于检查路径和 captured-byte 行为；测试显式假设 `gamma_ps=0.2`、stationary start 与狭窄 supports，得到包含输入 `a_t m=0.5` 的区间。改变 snapshot 原路径中的 NPZ 不影响捕获结果，sealed split 会被拒绝；接口始终返回 `common_bias_bound_C=null`、`physical_score=null`、`certified=false`。

该项新增定向 reader/interval 测试 **18 passed**；随后 PR #5 checkout 完整 `python -m pytest -q tests` 为 **293 passed in 3.92 s**，`git diff --check` 通过。它只验证可复现读取/传播、分母与 fail-closed 路径；4,000 行 toy 不验证独立链、伪谱隙、真实 support、初始 TV、anchor 与 score 的独立性、正谱假设或 E-reference bridge，也没有读取物理或 sealed 数据。后续应先由未参与该代码的 reviewer 审公式与目标对应；再由获准 development/calibration bytes 和独立链/支持收据验证区间覆盖与宽度。若在可信 assumptions 下 identified set 半径仍超过 `C/R=0.01`，则该 anchor 方案只能作为风险/排序区间或 abstention 辅助，不能变成点值 physical score。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed splits closed，不启动 GPU/QUDA。

### 2026-11-28 将共同 target identified set 传播为 bounded-risk 排序区间

新增 [`bounded_block_risk_setwise.py`](bounded_block_risk_setwise.py)：输入预先给定的**共同** target 区间 `[m_lo,m_hi]`、每个 planned block 的 reference/candidate 预测、valid mask 和既定 `R`，逐点计算

```text
s_i(m) = clip(((m-y_ref,i)^2 - (m-y_cand,i)^2) / R^2, -1, 1)
```

目标 `m` 在所有 block 间共享；失败 block 在每个 `m` 下都记 `-1`，仍留在 planned denominator。因为未剪裁差是关于 `m` 的仿射函数，剪裁后仅在 `±1` 处折转，所以有限区间上的精确极值只需检查两个端点和所有落入区间的 clipping breakpoints。实现对观测量作共同缩放，避免直接平方造成 overflow；若所有块均失败则输出 `ABSTAIN_NO_VALID_BLOCKS`。

例：单一有效 block 取 `y_ref=0, y_cand=1, R=1`，则 `[0,1]` 上的 normalized score set 是 `[-1,1]`，排序不确定；若目标集缩为 `[0,0.4]`，范围为 `[-1,-0.2]`，reference 在整个集合上占优；若为 `[0.6,1]`，范围为 `[0.2,1]`，candidate 在整个集合上占优。图文数据流：`共同 anchor/reference target set + paired block predictions -> endpoints/breakpoints -> clipped planned-mean score range (failed=-1) -> 检查全区间符号是否一致 -> 输出区间或 abstain`。

新增 [`test_pion_bounded_block_risk_setwise.py`](../../tests/test_pion_bounded_block_risk_setwise.py)：覆盖排序翻转、breakpoint 极值与 100,001 点 dense scan 对照、失败块分母、极端有限数值、全失败弃权和非法输入。该函数只传播调用者提供的集合，明确返回 `confidence_coverage=null`、`target_bridge_status=not_verified_here`、`certified=false`、`physical_score=null`；它不证明集合覆盖真实目标，也不替代 score-chain dependence bound、anchor-to-E-reference bridge 或独立 review。专项测试 **23 passed**，本轮完整 Pion CPU suite **298 passed in 4.89 s**。

后续若获准且未封存的 reference/anchor package 到位，应从同一 immutable snapshot 构造具有独立 coverage receipt 的 target set，随后同时传播 target-set 不确定性与 bounded block-risk sampling uncertainty；两者不可合并或互相替代。若最终风险区间跨零则报告排序 unresolved；即使符号一致，也必须先完成 coverage、共同 target correspondence、依赖界与独立审阅，才可考虑物理解释。在这些 receipts 缺失时保留本 helper 作为诊断性部分识别工具，保持 `NOT_READY/UNCERTIFIED` 和封存数据关闭。

### 2026-11-28 Pion bounded-score 原始差值的实数校验补齐

检查 `bounded_block_scores` 与 `conditional_block_risk_lcb` 发现，两处把 `raw_differences` 直接 cast 为浮点数；复数输入会丢掉虚部后继续参与点值 score，超出 float 范围的大整数则可能把底层 `OverflowError` 传给调用方。现两入口共用严格转换，只接受整数/浮点数组，拒绝 complex、object/string、bool 与不能安全表示的结构；对已是浮点型且标为失败的 block，仍保留原有规则，允许其差值为 NaN/Inf，并直接赋分 `-1`。有效 block 仍必须有限。

文字诊断：`raw difference array -> numeric real dtype gate -> reject complex/object/string/bool -> valid-mask finite check -> valid score=clip(d/R²,-1,1); failed slot=-1 -> full planned denominator -> conditional bound or ABSTAIN`。新增负控覆盖非零虚部、`10**400`、数字字符串与布尔输入；`tests/test_pion_bounded_block_risk_score.py` **14 passed**，本轮 PR #5 全套 CPU tests **302 passed**。这只关闭 dtype 转换旁路，不提供有效 block 的来源认证、score-specific dependence bound、anchor/reference bridge 或独立 common-bias coverage；因此 Pion 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-28 将严格实数转换提取到共享 core

随后复核发现 Optimize 与 Wilson 的同类输入入口也各自需要实数转换。为避免三个任务各维护略有差异的保护，新增 [`core/numerics.py`](../../core/numerics.py)：`as_real_float_array` 统一拒绝 complex、bool、字符串/object、不能转成 float64 的值，以及大于 `2^53` 而不能被 float64 精确表示的整数；它保留 NaN/Inf，让 Pion 的有效/失败 block 规则继续由本任务处理。`as_finite_real` 为 task scalar 参数提供有限实数转换。Pion bounded-score 构造器现在调用共享数组 helper，仍保留 valid-only finite check 和失败分数 `-1`。

文字流程：`shared core type/exactness gate -> Pion valid-mask rule -> clip valid d/R² -> failed=-1 -> fixed planned denominator -> conditional LCB/ABSTAIN`。共享 helper 的单元测试与 Pion score 回归共 **28 passed**；PR #5 全套 CPU suite **316 passed**。这改善的是跨任务软件一致性与数值输入审计；不改变 bounded block-risk estimand，也不提供 dependence、anchor/common-bias、E-reference 证据或 sealed-data 授权。物理状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-28 Pion score 共享依赖加入源码闭包

共享 `core/numerics.py` 不只是一个输入转换实现；它会改变 `bounded_block_risk_score.py` 的可接受输入和拒绝行为。因此现把它加入 Pion `TaskSpec.dependencies`，使冻结 submission 对这个依赖也做源码指纹检查；新生成的 bounded-risk contract、anchor-coverage、exact robustness 与 Markov-gap 诊断会保留 helper 字节并由 artifact manifest 覆盖。anchor-coverage receipt wrapper 也将该 helper 作为 wrapper/source dependency 单独记录。既有 `source_report` 会原样复制和校验，不会被伪装成采用新代码生成的历史报告。

文字流程：`TaskSpec -> bounded score -> core/numerics -> dependency digest -> report source snapshot -> artifact SHA-256`；保存的 MC 输入/单元格结果另作为历史输入校验，不重跑模拟。覆盖 `TaskSpec`、contract receipt、anchor coverage 与 Markov report source-map 的 PR #5 全仓 CPU suite **317 passed**，`git diff --check` 通过。源码哈希只证明被指向的代码字节；它不证明输入来源、score-chain 独立性、anchor 覆盖或 common-bias bound。

**下一步交接：**后续新增 scorer 或改变 score 的数值 helper 时，同时更新 TaskSpec dependency map 和新报告 source snapshots；不得重写旧报告的来源。若要向物理结论推进，仍需同一 immutable snapshot 上的独立 block/gamma-ps/初始 TV receipt、anchor scalar/coverage/support receipt、候选盲 E-reference target bridge、score-anchor 共偏差 `C/R` 界及独立审阅。任何缺项保持 `ABSTAIN/NOT_READY`、`physical_score=null`；封存输入仍关闭。

### 2026-11-28 setwise bounded-risk reader 的严格实数入口

源码复核发现新 `bounded_block_risk_setwise` 的 target/reference/candidate 路径仍使用裸 `np.asarray(..., dtype=float)`；这与已完成的 `bounded_block_risk_scores` 输入合同不一致，数字字符串可能被解析为数据，complex 可能丢弃虚部，超大整数的错误形式也依赖 NumPy 转换行为。另有 target interval 与 `R` 使用局部 `float()` 转换，超过 float64 精确整数界的输入会先舍入再计算。现让数组及 scalar 都复用 [`core/numerics.py`](../../core/numerics.py) 的 `as_real_float_array` / `as_finite_real`；valid mask、失败 block 分数 `-1`、finite-valid 检查及 score estimand 均不变。

新增 negative-control parametrized tests 覆盖 reference 与 candidate 两个参数位上的 bool、数字字符串、complex、`10**400`，也覆盖 target endpoint 与 `R` 中的 `2^53+1` 精度损失；这些输入一律在打分前 `ValueError`，合法有限数组、失败 mask 及既有排序范围测试继续通过。文字流程：`raw paired predictions + target/R scalars -> shared exact-real/float64 representability gate -> task-specific planned/valid mask -> valid finite checks -> clipped score-set range; failed=-1`。当前定向测试 `python -m pytest -q tests/test_pion_bounded_block_risk_setwise.py` 为 **15 passed**；当前 PR #5 全 suite `python -m pytest -q tests` 为 **327 passed in 5.38 s**，`git diff --check` 通过。

此 helper 仍只是可选的 set-valued risk 传播器，没有并入冻结 TaskSpec/evaluator；若后续将它用于报告，必须把 helper 与 `core/numerics.py` 一并纳入新报告的依赖闭包和源码快照，不能借用旧报告 hashes。target-set coverage、共同 estimand 对应、score-chain sampling uncertainty、anchor-to-E-reference bridge 与独立审阅仍未闭合，Pion 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 setwise 风险区间与 Markov 抽样下界的条件组合

新增可选诊断 [`bounded_block_risk_setwise_markov.py`](bounded_block_risk_setwise_markov.py)，把共同 target interval 上的 setwise bounded-risk 与已有 support-only Markov Eq. (3.26) 下界组合。每个冻结 target grid 点都用同一 planned block chain 评分；失败 block 保持 `-1`。若 valid reference/candidate 预测都在宽度不超过 `R` 的同一 domain，则

```text
s_i(m)=clip(((m-y_ref,i)^2-(m-y_cand,i)^2)/R^2, -1, 1)
|s_i(m)-s_i(m')| <= 2 |m-m'| / R
uniform_LCB = max(-1, min_grid LCB(m_j) - h/R)
```

其中 `h` 是向上界定的最大相邻 grid 间距；调用 support-gap Markov helper 时把同时比较数设为 `family × grid_points`，因此离散 target points 与已有 candidate family 一并进入 tail factor。实现用精确二进制有理数计算 target/domain 宽度、网格段数及插值罚项的向上舍入；网格超出调用者限制或硬上限 **4096** 时 fail closed。

文字数据流：`paired planned predictions + common target interval + frozen prediction domain -> 检查 domain width<=R -> 生成间距<=mesh_step_R*R 的 target grid -> 每个点计算 bounded scores (failed=-1) -> Markov Eq.(3.26) 同时下界 (family×grid size) -> 减去 h/R Lipschitz cover penalty -> 返回 interval-uniform conditional lower bound 或 all-failed abstention`。

新增 [`test_pion_bounded_block_risk_setwise_markov.py`](../../tests/test_pion_bounded_block_risk_setwise_markov.py) **10 passed**；PR #5 当前完整 CPU suite **337 passed in 5.23 s**，`py_compile` 与 `git diff --check` 通过。测试将组合下界与精确 breakpoint setwise 风险范围对照，核对 family 扩大后 Eq. (3.26) radius、最大 mesh penalty、planned/failed 分母、全失败弃权，以及预测域、网格、receipt 与 lossless numeric 输入负控；singleton target-set case 另与底层 Markov reducer 对照，覆盖非零初始 TV 与 anchor shift 修正。它们是确定性软件夹具，不是 coverage 模拟或物理测量。该方法只给条件下界：interval coverage 和可能的 residual anchor bridge 必须共同纳入 `alpha_anchor`；随机 target set 必须独立于 score chain 或有有效 joint/conditional 证明；pseudo-gap、TV、schedule 与 receipts 的真实性仍由外部审阅。helper 仅校验 receipt 字符串形状，不验其授权/内容；未接入冻结 TaskSpec/evaluator，也未生成可用于任务判决的 score。Pion 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

若今后把此组合路线纳入报告，source closure 至少要包括本 helper、`bounded_block_risk_setwise.py`、`bounded_block_risk_markov_varying.py` 与 `core/numerics.py`，并从同一输入快照生成新的报告和 hashes；不能复用旧 artifacts。接入之前还需独立审稿人核对 Eq. (3.26) family/alpha 计数与 Lipschitz 覆盖推导，并以获准 open calibration package 给出 target-set coverage、同一物理量/单位、score-chain gap/TV、prediction-domain 与 anchor-to-E bridge 证据。任一缺项继续 abstain，严禁读取 sealed split 或启动 GPU/QUDA。

### 2026-11-28 setwise Markov LCB 的有限状态条件覆盖屏查

为给 support-gap Eq. (3.26) 与 target-set Lipschitz cover 的组合增加一个可重复的有限状态覆盖屏查，新增 [`bounded_block_risk_markov_coverage_screen.py`](bounded_block_risk_markov_coverage_screen.py) 与报告目录 [`bounded_block_risk_markov_coverage_20261128_v1`](bounded_block_risk_markov_coverage_20261128_v1/README.md)。协议先冻结一个可精确求值的可逆二态链：转移矩阵 `[[1-γ/2, γ/2], [γ/2, 1-γ/2]]`、平稳分布 `(1/2,1/2)`，因此 pseudo-gap 恰为设定的 `γ∈{0.25,0.5,1}`。每个独立链含 4096 个 planned states，从平稳分布起始；reference prediction 是链状态 `0/1`，candidate 固定为 `0.5`，目标区间固定为 `[0.45,0.55]`，`R=1`。此时对整个目标区间的真实平稳期望 bounded score 可解析得 `0.25`。

每个 `γ` 使用 1000 条独立链、共计 3,000 条和 12,288,000 个链状态。lower bound 直接复用生产精确有理数 target-grid builder；`[0.45,0.55]` 在 float64 输入下形成 **3 点**网格，family 计数是 3，向上覆盖罚是 `0.050000000000000044`，不可把名义 `mesh_step_R=0.10` 直接当实际最大间距。屏查计算 `0/1000` 未覆盖，三格 Wilson 95% MC interval 均为 `[0.9962,1.0000]`；正 LCB 比例分别为 `0/1000`、`961/1000`、`1000/1000`，中位 uniform LCB 为 `-0.1200`、`0.0019`、`0.0731`。图文显示此条件界在给定 gap 且样本足够时覆盖良好，但低 gap 会保守到不能给正排序；高 coverage 不能替代有用性或真实 gap receipt。

文字数据流：`冻结二态 reversible transition 与 disjoint seeds -> exact-stationary starts -> 同一 prediction/target set 的 statewise bounded scores -> 生产 helper 的 exact grid / grid family / Eq. (3.26) radius / h/R cover -> 以解析 true mean 计覆盖与正 LCB -> coverage/sharpness 图`。初稿的向量化检查把目标区间误当两点网格；与生产 helper 对照时发现精确 float 网格实际有三点，随后改为直接复用 exact-rational grid builder，并相应增加同时比较数、重算 radius 与 cover penalty，最终报告是在修正后生成。报告保存协议、seed、逐链 CSV、summary、源码 SHA-256 和图；`tests/test_pion_bounded_block_risk_markov_coverage_screen.py` **2 passed**，其中一项逐链把向量化输出对照生产 setwise helper。PR #5 当前完整 CPU suite **339 passed in 4.81 s**，`py_compile`、`git diff --check` 通过；报告内 **6/6 artifact hashes** 与 **5/5 source hashes** 匹配。该屏查只证明一个简单二态 reversible model 的软件/条件表现；没有测 HMC、非平稳初始 law、实际 score schedule、target-set coverage 或 anchor bridge。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

该结果支持保留集合值 bounded-risk 作诊断/部分识别的主路线，但不构成物理判决。继续工作优先级更新为：①用不依赖同一 score chain 的 anchor receipt 或有效 joint/conditional bound 证明目标集合覆盖；②从同一可审计物理量/单位给出 target interval 与预测域；③提供 score-specific block-chain `gamma_ps`、initial-TV 和失败分母证据；④Eq. (3.26) 常数、alpha family 与 exact grid 插值的本地自审已在下节完成，若用于发表或物理判决，再由独立 reviewer 复核；⑤仅当这些凭据获准且齐备后才评估 evaluator/TaskSpec 接入。任一步缺失都应输出区间或 `ABSTAIN`，不得将本屏查的随机种子、γ 或 LCB 写成项目物理证据。

### 2026-11-28 按用户授权完成 setwise Markov 界的内部公式审查

我自行逐项对照 [Paulin corrected arXiv v5, Theorem 3.11, Eq. (3.26), Proposition 3.15, Eq. (3.29)](https://arxiv.org/html/1212.2015v5)，并批准它继续作为**条件式 diagnostic helper** 使用。对一组 `F` 个预先固定的时变 score maps，记 `L=log(2F/alpha_score)`、`C=max_i ||f_i-E_pi f_i||_∞`、`V=Σ_i Var_pi(f_i)`、`A=M/k_ps`；从 Eq. (3.26) 反解得到 sum deviation radius

```text
t = [20*C*A*L + sqrt((20*C*A*L)^2 + 32*gamma_ps*V*L)] / (2*gamma_ps)
```

与 `time_varying_markov_radius(...)` 中 `linear=20*C*A*L`、`variance_term=8*L*V`、`sqrt(linear²+4*gamma_ps*variance_term)` 一致。归一分数在 `[-1,1]` 令 `C<=2`、`Var_pi(f_i)<=1`；gap-only 版本用 `k_ps<=ceil(1/gamma_lower)`，把每个 residue variance 保守膨胀到 `ceil(N/k_ps)`，从而 `M/k_ps=1`、`V<=N+ceil(1/gamma_lower)-1`。没有把 corrected preprint 的时变函数不等式误写成固定 `f` 版本，也没有把尚待收据支持的 `k_ps`/gap 当成估计量。

nonstationary 项另按同一 v5 Proposition 3.15 Eq. (3.29) 处理：burn-in 后总变差 `delta` 使 tail probability 每个 comparison 至多增加 `delta`，因此代码把 `F*delta` 从 `alpha_score` 中扣掉；对 `[-1,1]` score 的初始分布期望偏移再扣 `2*delta`。这是双重保守的分配，不把一项当成另一项；`anchor_score_shift_bound` 仍单独扣除。target interval 覆盖则依赖外部 `alpha_anchor` receipt。setwise score 对 `m` 的导数绝对值不超过 `2/R`；最近网格点距离不超过最大网格间距 `h/2`，故统一下界减 `h/R`。覆盖和 family 数都在 2026-11-28 screen 的 exact-grid 修正中与 production builder 对齐。

**内部审查结论：**公式常数、family tail factor、gap-only variance inflation、TV/anchor 各自的代价和 Lipschitz 网格罚项与代码实现一致；此前屏查 test 也发现并修正了 2 点/3 点网格差异。按用户授权，我把“公式本身仍待本 agent 审核”从本地未决项中关闭。该自审不是独立研究者 review，也不验证任何 receipt 的来源/授权/真实性；若要给物理解释或进入冻结 evaluator，仍必须另有真实 chain gap/TV、target-set coverage、anchor-to-E common-bias bridge、同一物理单位及候选盲 reference 证据。Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 非可逆链与非平稳初态 TV 修正屏查

在先前可逆、平稳二态屏查之外，新增 [`bounded_block_risk_nonreversible_tv_coverage_screen.py`](bounded_block_risk_nonreversible_tv_coverage_screen.py) 和独立报告 [`bounded_block_risk_nonreversible_tv_coverage_20261128_v1/README.md`](bounded_block_risk_nonreversible_tv_coverage_20261128_v1/README.md)。该 finite-state toy 用三态有向环转移 `P=0.5I+0.5C`：平稳分布均匀且 detailed balance 明确失败；非平凡本征值模长均为 `1/2`，故 normal-kernel pseudo-gap `max_k(1-(1/2)^(2k))/k = 3/4`。每条链从 state 0 出发，丢弃 8 次转移后取 16,384 个评分状态。burn-in 后初态总变差精确为 `1/384`，传给生产 reader 的值向上取一浮点 ulp；score helper 同时扣除 `3×TV` 的 family alpha 代价和 `2×TV` 的均值偏移。

冻结 score 对比是 reference `(0,0.5,1)`、candidate `0.5`、共同 target interval `[0.45,0.55]`、`R=1`。在目标区间内，平稳风险差逐 target 恰为 `1/6`。用单一固定 seed `202611281709` 的独立伪随机行流生成 1,000 条 chain，共 16,384,000 个有效评分状态；失败/弃权 `0/0`。均匀 LCB 覆盖 `1000/1000`，Wilson 95% Monte Carlo interval `[0.99617,1]`；median LCB `0.04371`，positive-LCB `1000/1000`。这与前一可逆屏查结果构成不同转移算子/初态条件的补充图证，不将两份模拟混作独立物理重复。图在报告 [`coverage_and_sharpness.png`](bounded_block_risk_nonreversible_tv_coverage_20261128_v1/coverage_and_sharpness.png)；其左图给覆盖率与 Monte Carlo 区间，右图把 median LCB 和精确真值 `1/6` 对照。

文字流程：

~~~text
固定 state 0 -> 8 次有向环 burn-in -> 精确 TV=1/384
  -> 16,384 个 scored states -> production exact target grid (3 点)
  -> pseudo-gap family bound + family×TV alpha 扣减 + 2×TV 均值罚项
  -> h/R 连续区间覆盖罚项 -> interval-uniform LCB / 覆盖率图
~~~

三项新定向测试 **3 passed**；PR #5 当前完整 CPU suite **342 passed**；compile-only 检查与 `git diff --check` 通过。报告的 6/6 artifact hashes 与 6/6 source hashes 均复核一致。此屏查只支持：在这个已知 normal 非可逆有限态链、解析 pseudo-gap/TV 完全正确且目标集固定的条件下，生产 helper 的 TV 扣减路径数值上保守并有正下界；它不验证 HMC 链的 gap、TV、score schedule、target interval 选择、anchor coverage 或 anchor-to-E bridge，也不是独立统计 review。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed input closed。只有出现能改变方法决策的新依赖类别才继续合成屏查；下一实质门仍是获准的物理 target/anchor/common-bias/chain receipts 与独立 reviewer。

### 2026-11-28 独立随机 anchor set 与 Markov score chain 的联合覆盖屏查

此前的可逆与非可逆覆盖屏查都把 target interval 固定，因此没有走过“独立 anchor 样本生成随机 target set，再对另一条相关 score chain 做同时下界”的完整数据路径。本节新增 [`bounded_block_risk_independent_anchor_coverage_screen.py`](bounded_block_risk_independent_anchor_coverage_screen.py) 与图文报告 [`bounded_block_risk_independent_anchor_coverage_20261128_v1/README.md`](bounded_block_risk_independent_anchor_coverage_20261128_v1/README.md)，补齐这一独立随机 anchor 事件。

冻结的 synthetic protocol 对每个 pseudo-gap `gamma_ps={0.50,0.75,1.00}` 生成 1,000 对独立重复：anchor stream 各抽 256 个 `Bernoulli(p=0.4)` observation，以 `alpha_anchor=0.025` 构造 two-sided exact Clopper-Pearson target interval；score stream 各生成 16,384 个状态，转移取 `lambda=sqrt(1-gamma_ps)`、`P01=(1-lambda)0.4`、`P10=(1-lambda)0.6`，由精确平稳分布起始。anchor 与 score 使用分开的 NumPy Generator 与不相交 seed 区间。score 是 ref=`state∈{0,1}`、candidate=`0.5`、`R=1` 的 clipped squared-risk difference；production exact target-grid builder 与 support-gap Eq. (3.26) 产生全区间 LCB。真均值可解析写为 `E[s(m)]=(1-2p)m-1/4+p=0.2m+0.15`，所以逐个随机 target interval 的精确最小值是直接解析计算的。

图示结果：anchor coverage 分别为 **977/1000、977/1000、979/1000**（Wilson 95% MC 区间依次 `[0.9657,0.9846]`、`[0.9657,0.9846]`、`[0.9681,0.9862]`）；score-uniform coverage 三档均为 **1000/1000**（Wilson 下界 `0.9962`）；joint coverage 为 **977/1000、977/1000、979/1000**，均高于协议的 union-bound 下界 0.95。三档 median target interval width 约 `0.140`；median exact interval minimum score 约 `0.216`；median uniform LCB 为 `0.059/0.077/0.087`，相应 median LCB slack 为 `0.158/0.139/0.129`，正 LCB 率均为 100%。联合事件与 anchor 事件计数相同，是因为这个高样本量 toy 中所有 score 下界都覆盖，并非 joint 条件被省略。

分母与留存：计划/有效 anchor-score pairs 为 **3,000/3,000**，anchor observation 为 **768,000/768,000**，score states 为 **49,152,000/49,152,000**；失败、弃权皆为 0。`synthetic_inputs.npz` 保存全部 anchor Bernoulli 序列与 score-chain 状态（little-endian bit-packed），`replicate_results.csv` 保存 3,000 个逐 replicate target interval、计数、覆盖事件与 slack；协议和源码快照含哈希。独立重建 packed arrays 后，anchor/state1 计数与逐行结果一致；7 个 artifact hashes 与 7 个 source snapshot hashes 均匹配。定向测试 `tests/test_pion_bounded_block_risk_independent_anchor_coverage.py` **4 passed**，其中向量化 LCB 与生产 helper 在随机 anchor interval 上逐 replicate 对照。

文字流程：

~~~text
independent iid anchor sample (n=256) -> exact random target interval (alpha_anchor=.025)
                                                        |
separate stationary Markov chain (N=16,384) -> exact target grid + support-gap score LCB
                                                        |
                  interval covers p AND uniform LCB <= exact minimum over interval
                                                        |
                      anchor / score / joint coverage + MC interval + sharpness plot
~~~

这关闭的是“独立随机 anchor set 是否真的进入联合覆盖计算”的合成软件边界。95% 是协议假设下的解析 union-bound 下界；Wilson 区间只描述有限模拟的 Monte Carlo 波动。屏查仍假设 anchor IID、score-chain pseudo-gap 已知、初态精确平稳、真 target 为已知 `p`，没有验证实际 HMC independence/gap/TV、E-anchor 到物理 target 的 correspondence、共同偏差 `C`、prediction support、物理单位、reference gate 或独立审阅。因而它不认证真实 anchor coverage，也不改变 Pion 的 `NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data closed 状态。

**后续边界：**随机 anchor + 独立 score chain 的 toy 数据路径、误差分配、生产 helper 数值对照、图文诊断与 raw-data 追踪均已完成；不要继续重复相同 Bernoulli/two-state 参数网格。Pion 下一步只能使用开放且获准的同一 immutable snapshot，给出 anchor-chain scalar map/support/coverage 收据、score-chain block/gamma-ps/initial-TV 收据、候选盲 E-reference target bridge、`C/R` common-bias 上界及独立审阅。sealed E/gap/validation/holdout/confirmation 仍关闭，因此 Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。若没有上述新来源，转做 Optimize/Wilson 中不依赖这些封存输入的 CPU 软件/方法边界，不要用新的合成覆盖取代物理证据。

### 2026-11-28 非均匀四态、非平稳初态的独立 anchor + Markov score 联合屏查

为覆盖与已有对称二态及均匀三态有向环不同的依赖类别，新增 [屏查脚本](bounded_block_risk_nonuniform_multistate_coverage_screen.py)、三项历史测试（测试源码已按 2026-12-06 测试精简记录删除）和[图文报告](bounded_block_risk_nonuniform_multistate_coverage_20261128_v1/README.md)。该机制使用非均匀平稳分布 `pi=(0.05,0.15,0.30,0.50)`、可逆 refresh-or-stay 转移 `P=0.7 I+0.3 1 pi`，并从固定 state 0 开始。解析谱为 `1,0.7,0.7,0.7`，pseudo-gap `1-0.7^2=0.51`；burn-in 24 次转移后的初态 TV 精确值为 `(1-pi[0])*0.7^24`，报告向上舍入后传给生产 setwise-Markov reader。每 replicate 独立生成 `n=256`、`p=0.4` 的 Bernoulli anchor set 与 `N=16,384` 状态的 score chain；anchor 用 two-sided Clopper-Pearson `alpha_anchor=.025`，score family 取 `.025` 并为 TV 按比较数扣除 `family*TV` 的 alpha 与 `2*TV` 的均值罚项。随机 anchor interval 用生产 exact grid；状态参考值 `(0,.25,.75,1)`、candidate `.5`、`R=1`，真期望对 target 为 affine，故每个随机区间的真最小值可直接算出。

固定两个 seed 完成 1,000 个 replicate：anchor coverage `982/1000=98.2%`（Wilson 95% Monte Carlo 区间 `[97.17%,98.86%]`），score-uniform coverage `1000/1000`（区间下界 `99.62%`），joint coverage `982/1000`；协议 union-bound joint 下界为 `95%`。median target width=`0.1402`，median exact interval minimum=`0.1813`，median LCB=`0.0657`，LCB positive=`1000/1000`。planned/valid pairs=`1000/1000`、anchors=`256,000/256,000`、scored states=`16,384,000/16,384,000`，失败与 abstain 均为 0。8 个 replicate 的向量化计算与 production helper 最大差 `5.55e-17`（容差 `2e-14`）。报告保留逐 replicate CSV、压缩原始样本、protocol、runtime、源码快照和图；12/12 artifact hashes 与 6/6 source hashes 复核匹配。复现命令为 `python tasks/pion_projection/bounded_block_risk_nonuniform_multistate_coverage_screen.py --output <new-empty-directory>`。

三项新增测试 **3 passed**，覆盖转移矩阵平稳性/详细平衡/谱、burn-in TV 恒等式、固定 seed 可重现性、planned 分母以及 production-helper 数值一致性；脚本的直接入口 `--help` 与 `py_compile` 通过。本轮 PR #5 checkout 的完整 `python -m pytest -q tests` 为 **349 passed in 7.31 s**，`git diff --check` 通过。图文解释的是这个人为构造的四态 DGP；它显示现有联合下界在此例保守且有用，但不证明真实 HMC 的 pseudo-gap、初态 TV 或 anchor target correspondence，也不建立 scalar map/support、`C/R` common-bias bridge 或物理误差界。下一步停止重复类似合成 coverage 参数扫网格，优先继续 Optimize/Wilson 的 CPU 可执行边界；物理 Pion 仍需开放且获准的同 snapshot receipts 与独立审阅。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-29 当前开放输入盘点与停止规则

本次只盘点 PR #5 工作树内已有文件名与 TODO/报告索引，没有打开 sealed split。`tasks/pion_projection/` 中现存的两个 `synthetic_inputs.npz` 属于独立 anchor / 非均匀多态 coverage 屏查；`results/pion_projection/` 找到的六个 NPZ 均位于既有 bounded-risk Monte Carlo / coverage 报告目录。当前盘点没有发现 raw gauge、propagator 或 correlator 文件，也没有同一 immutable snapshot 下可重算的开放 E-chain reference、逐配置 anchor scalar、链依赖和初态 TV receipts。存档 D-development 文件是既有诊断报告/源码快照，不能替代新的 anchor source package。由此，现有证据仍无法估计真实 `gamma_ps`/TV、证明 anchor map/support、闭合 `C/R<=0.01` 或验证其与 candidate-blind E-reference 的对应关系；不再为这些缺口新增同类 toy 或重复读取历史 summary。

文字流程：`当前工作树文件清单 -> 区分 synthetic arrays 与历史 report -> 未发现开放原始 anchor/E-chain bytes -> 不估计物理 dependence 或 common bias -> 保留 ABSTAIN/NOT_READY`。下一位实施者只在收到明确标记为 open/calibration 且获准的 source package 后，先做 immutable capture/hash 与完整分母检查，再核验固定 scalar map/support、独立链的 gap/初态 TV、E-reference target bridge 和 `C` 界；报告须画 anchor scalar/trace/bias envelope，或给出含 source hash 与 planned/valid/failed/abstained 的文字数据流。用户此前要求 sealed E/gap/validation/holdout/confirmation 保持关闭；本 agent 自行选择方法和执行源码/CPU复核不改变该数据边界。Pion TODO 保留，直到这些非合成证据真实到位。

### 2026-11-29 PR #5 全套 CPU 回归复核

对当前 PR #5 checkout 重新运行 `python -m pytest -q tests`：**349 passed in 5.45 s**。这次只复核现存实现，没有新增 Pion 方法或重跑 Monte Carlo 报告。上节的文件清单/数据流审计仍是当前边界：没有发现开放的 raw gauge / propagator / correlator 或 anchor/E-chain source receipt，因此不继续相同 synthetic coverage 扫描；下一步仍需获准的 open calibration snapshot、独立链依赖与初始 TV、anchor target/support、候选盲 E-reference bridge、`C/R` 界及独立审阅。Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-29 项目明示原始数据路径可用性核验

为排除“数据只是不在仓库树内”的可能，重新检查任务规格明确列出的 `/data/jinchen/ensembles/S16T16`；当前执行环境回报 `exists=false`、`is_dir=false`。规格所列的忽略目录 `.cache/pion_projection/propagators/` 在 PR #5 checkout 也不存在。没有打开任何数据文件或 sealed split；task spec 所称的 50 个配置因此当前不可读，不能拿归档 summary 反推逐配置 anchor scalar、独立链 gap/TV 或 `C` bridge。针对 `S16T16` / Wilson `β=6.0` / `κ=0.14` 的公开数据搜索未找到可用的同规格原始 package；不以其他系综或合成数组替代。

文字结论：`任务规格指定的 S16T16 路径 -> 当前 host 不存在；propagator cache -> 不存在；归档图文 -> 只有历史诊断 -> 不运行真实 anchor/reference -> 保持 ABSTAIN/NOT_READY`。因此 blocker 是 source bytes 当前不在环境中，而非尚未选择公式；Pion 的 Markov anchor、`a_t m_pi`、`R=2.9`、clip、`delta_star` 与误差预算默认值已冻结。继续工作的最小外部变化是把明确开放的 S16T16 development/calibration package 挂载到可读路径，或提供另一份同规格、明确开放的 immutable snapshot；sealed E/gap/validation/holdout/confirmation 仍不可读。

### 2026-11-30 理论依赖收敛：路径块可继承链界，anchor common-bias 仍须实证/受限谱类

本节补充现有合同的数学路线，没有读取 S16T16 或 sealed bytes，也没有把假设填成收据。

**路径块依赖定理（score 与 anchor 分别应用）。**设 saved configuration 是齐次 Markov kernel `P` 的状态，平稳分布为 `pi`；把不重叠的 `L` 个连续状态固定组成路径块 `B_j=(X_(jL+1),...,X_((j+1)L))`，诱导块链为 `K_L`。路径首态的条件期望与末态投影给出精确范数关系 `||K_L^k-Pi_B||_2=||P^((k-1)L+1)-Pi||_2`，故 `gamma_ps(K_L)=sup_k{[1-||P^((k-1)L+1)-Pi||_2^2]/k}`。若实际 sampler 审核证明 `||P^m-Pi||_2<=beta<1`，取 `k=1+ceil((m-1)/L)`，即有 `gamma_ps(K_L)>=(1-beta^2)/k`。当前 `gamma_ps>=0.20` 可由同一实际 sampler 的 m-step 收缩证明加固定 path-block 映射导出，不必另估 score 序列的 Markov 转移矩阵；但配置间距、ESS、图或 toy gap 都不能提供这个证明。

烧掉 `b` 个完整路径块后，首块 TV 与其首状态 TV 相等。若起始密度有已证界 `||d nu_0/d pi - 1||_2<=M`，则 `TV<=M/2 * beta^floor(bL/m)`；确定性冷起点通常没有有限 `M`，需另交 warm-start 或 uniform-mixing 证明。score map、candidate/训练参数和随机数方案须在独立评估前冻结；同链训练或跨块适应会改变条件初始律，需增广链后重证。文字流程：`实际 sampler P/pi -> m-step L2 收缩 -> 固定 nonoverlap path blocks(L) -> 推导 gamma_ps -> 将起始律 TV 映到首块 -> 现有 Bernstein gates`。

**接入本任务合同。**score-chain 与 anchor-chain 是两个独立目标，分别提交 updater/平稳律/保存节奏、配置到路径块的固定映射与 SHA-256、`m,beta` 收缩证明、真实初始律及 burn-in/TV 推导；分别满足现有 `gamma_ps>=0.20`、score 的 `burn_in_blocks=8`、anchor 的 `burn_in_units=8`（收据须说明单位如何映射到配置/路径块）以及 `TV<=0.001`。证明哈希分别绑定到现有 `block_chain_receipt_sha256`、`gamma_ps_receipt_sha256`、`initial_law_tv_receipt_sha256`，不改阈值，也不把 score 链收据复用给 anchor 链。没有真实 `P/pi/contraction` 或初态证明仍须 `ABSTAIN`。

**common-bias `C` 的条件性谱桥。**若 ensemble-mean PP correlator 有正周期谱 `C(t)=sum_n A_n cosh[m_n(8-t)]`，则 `r4=(C(3)+C(5))/(2C(4))=sum_n w_n cosh(m_n)`，其中 `w_n=A_n cosh(4m_n)/sum_j A_j cosh(4m_j)`，且 `m_eff(4)=acosh(r4)>=m_0`。若另有独立证明的全谱上界 `m_n<=M`，`M>m_0+delta`，以及 ground mass `m_0` 到目标的桥，则 excited fraction `f4=sum_(n>0)w_n` 满足 `f4<=[cosh(m_0+delta)-cosh(m_0)]/[cosh(M)-cosh(m_0)]` 时足以推出 `m_eff(4)-m_0<=delta`。这个式子只是 ensemble effective-mass 的条件界；拟合搜索区间 `[0.1,3]` 不是物理全谱上界，不能据此设 `M=3`。现有两组严格正谱在四时间特征上的差仅 `1.78e-15`、ground mass 却相差 `0.30`，已排除当前宽谱类下的普适小 `C`。此外，ensemble correlator 的非线性有效质量通常不等于逐配置 scalar 的均值；ensemble 正谱不自动给出每配置有界 map。因此 `C/R<=0.01` 仍须受限谱类包络或同快照 candidate-blind E-reference/anchor bridge，不能从 clipping、正谱性或 Markov 定理本身填数。

**接手规则。**理论方案现在已冻结为“路径块提升”可用于现有依赖收据的推导、“正谱+全谱上界”可作条件性 anchor-bias 桥；真实输入依赖仍未闭合。先用获准 open snapshot 生成分开的 score/anchor chain receipts，再检查能否证明全谱 `M` 与 target correspondence；否则保持 `C` 未知并 `ABSTAIN`。planned/valid/failed/abstained 物理分母仍 `0/0/0/0`；Pion 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-30 路径块证明的有限状态实现审计与数据源复核

把上一节的非重叠路径块定理交叉落实为有限状态矩阵屏查，代码与图文报告在 [PR #6 固定提交的共享实现](https://github.com/DianjunZhao/LatticeArena/blob/829906e0507cdfefcecff49af0ba7cf332007151/tasks/path_block_markov_operator_screen.py) 与[报告](https://github.com/DianjunZhao/LatticeArena/blob/829906e0507cdfefcecff49af0ba7cf332007151/tasks/path_block_markov_operator_20261130_v1/README.md)：两个非可逆和一个非均匀可逆三态核、`L=1,2,3`、`k=1..4`；36/36 个算子范数比较最大差 `1.11e-16`，9/9 个 burn-in TV 恒等式最大差 `2.08e-17`，9/9 个由 source-side `m` 步 contraction 推出的下界不超过所选 `k` 的直接贡献。`L=1` 的块核与原转移矩阵逐项相等有专门负控。图中左/右两面板显示范数与 TV 恒等式落在对角线，中心面板并列展示 `m` 步下界、所选 `k` 贡献和 `k=1..4` 最大项。此结果仅审计有限状态代数和代码索引；没有给 score-chain 或 anchor-chain 的 production receipt，物理依赖分母继续 `0/0/0/0`。

再次确认本 host 没有 `/data/jinchen/ensembles/S16T16`、`.cache/pion_projection/propagators` 或 `/data` 根目录。公开目录交叉检查只覆盖所查目录：DESY 列出的 quenched `beta=6` 例子几何是 `16×39`、`24×39`、`16^3×24` 或 `16^3×32`，不是任务指定 `16^4`；JLDG 的 CP-PACS 条目是 two-flavor、RG-improved gauge action 与 clover fermion 系综，参数和作用量也不同（[DESY Shared Lattices](https://www.desy.de/user/projects/Lattice/SharedData.html)、[JLDG CP-PACS](https://www.jldg.org/ildg-data/CPPACSconfig.html)、[JLDG catalog access](https://www.jldg.org/ildg-data/index.html)）。因此只是“本 host 和已检查目录未找到精确匹配的开放包”，不声称全球不存在，也不下载或代换系综。

下一步仍是收到明确 open/calibration、同一 immutable snapshot 后，分别做 score/anchor updater、固定映射、stationarity/contraction/初律 TV、anchor scalar/support/coverage、候选盲 E-reference target bridge 与 `C/R` common-bias 包络，并保留图或完整文字依赖流和 planned/valid/failed/abstained 分母。路径块屏查和目录检索都不能代替这些 receipt；Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

本轮 PR #5 checkout 的全套 CPU tests 复跑为 **349 passed in 5.97 s**；只更新本 TODO，无 Pion 源代码或测量输入改动。Pion 数据/物理依赖门仍未通过。

### 2026-11-30 扩展文献检索：参数匹配不等于开放配置包

扩展检索找到了曾使用精确 `16^4, beta=6.0, quenched` 参数的论文，因此把之前“未找到同规格配置”的表述收窄：Alles 等报告 150 个 `16^4` 配置，并说明由 hybrid-overrelaxed 方法生成、配置间隔 150 sweeps；Ueda 报告 100 个同几何/耦合的 quenched plaquette Wilson 配置、周期边界（[FERMILAB-PUB-97-169-T](https://lss.fnal.gov/archive/1997/pub/fermilab-pub-97-169-t.pdf)、[Ueda et al.](https://inspirehep.net/files/ed776755d1f0c5cb86b679a24a741d5c)）。两页给出的是论文及其分析描述；本次没有识别到 raw gauge configuration 下载链接、manifest 或可校验 source package，也没有证据表明它们与任务目录指定的 50 个配置是同一快照。论文中的配置数量/生成方式不能代替原始字节与 provenance。

因此更准确结论是：本 host 和已检查的公开目录仍没有可直接读取、身份可验的任务 snapshot；文献中存在相同几何/耦合的研究，但没有找到可直接复用的 raw package。也没有找到与当前 valence `kappa=0.14` 同链结果、anchor scalar、candidate-blind E-reference 或依赖/初态 TV receipts 的关联证据。不得因几何和 `beta` 相同而擅自接入论文样本；若将来取得可下载 archive，仍先验 Wilson gauge action、生成谱系、BC、字节哈希、配置 ID 与 valence source/sink 约定，并仅在明确 open/calibration split 上做 immutable capture。

随后检查到 Adelaide 的论文库还保存一篇 thesis，记载 quenched standard-Wilson pure-gauge 的 `S-4: beta=6.0, 16^4, 40 configs`；它确实补充了一个参数相符的出版记录，但配置数为 40，材料是学位论文 PDF，本次没有找到原始字节/manifest 可下载项，因此不能与指定的 50-config `S16T16` 认作同一 source（[thesis table and sample-generation description](https://digital.library.adelaide.edu.au/server/api/core/bitstreams/e73bc260-37b8-4dcb-8609-bed97717072a/content)）。[ILGTI 配置页](https://theory.tifr.res.in/~sgupta/ilgti/physics/configs.php)说明有些配置可按请求提供，但其公开列表所列的是有限温 `N_f=2` staggered 系综；它没有列出当前 quenched `16^4, beta=6.0` 目标。JLDG 当前目录列出的七组数据为 dynamical full-QCD ensembles，也没有该目标纯规范集合（[JLDG catalogue](https://www.jldg.org/ildg-data/)）。这些页面扩展了来源搜索面，但未提供可直接消费的 target bytes；没有向任何数据所有者发送请求。

### 2026-11-30 ILDG/JLDG facet catalog 的精确几何元数据查询

为避免只依赖 JLDG landing page 当前展示的七组数据，再查询其链接的公开 QCDml facet catalog：页面公开 `size` 等筛选项，向 `getensemble.php` 按该目录实际采用的维度格式提交 `size=16/16/16/16`，响应为 `[]`；默认 facet 响应的尺寸枚举也未包含 `16/16/16/16`。查询只取 ensemble 元数据，没有请求 XML 配置载荷或 gauge binaries。入口见[JLDG/ILDG catalog](https://www.jldg.org/ildg-data/index.html)与[QCDml Faceted Navigation](https://www.jldg.org/facetnavi/)；landing page 本身列出的当前七组 JLDG 数据也都是 dynamical full-QCD ensembles。

可复核的数据流：`公开 facet size values -> exact 16/16/16/16 query -> [] -> no catalog candidate -> 不读取/下载配置 -> source gate planned/valid/failed/abstained=1/0/0/1`。这收紧了“已检查的目录未找到目标几何”这一局部结论，但不能证明所有 ILDG、组内共享目录或论文作者存档都不存在同规格数据。即使后续发现几何与 `beta` 匹配的纯规范 ensemble，也不能替代任务所需同一 S16T16 snapshot、`kappa=0.14` correlators、anchor scalar、E-reference 或链依赖/初始 TV receipts。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed；下一步只在明确开放且身份可验的同快照原始材料出现时复用 immutable reader 与图文诊断流程。

### 2026-11-30 canonical checkout 的 Pion cache 路径复核

只检查目录结构与文件名后，发现 canonical project checkout 中 `.cache/pion_projection/propagators/` 目录本身存在，但截至本次扫描的四层范围内没有任何文件；PR #5 checkout 里的同名路径不存在。此前“路径不存在”指 PR 工作树，现明确区分工作树与 canonical checkout。没有读取缓存内容。输入盘点流：`canonical .cache -> propagators directory exists -> 0 file entries in inspected tree -> raw-input source gate 1/0/0/1`。这不改变任务规格路径 `/data/jinchen/ensembles/S16T16` 的缺失结论，也不把空目录当作授权数据；下一位实施者仍需同快照的开放 gauge/propagator/correlator、anchor/E-reference 和 dependency receipts。Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。


### 2026-11-30 固定域端点同时下界：随机 target set 的可选精确传播

本节给出下一版可实现的主方法候选；它不替代当前网格 helper，也不升级物理状态。令事前固定预测域 D=[a,b]=[0.1,3.0]、R=b-a=2.9。使用它的先决条件是：有独立理论或 candidate-blind reference 证据证明真实目标 m*∈D；每个有效计划块的 reference/candidate 预测均在 D；预测值、有效/失败掩码和候选选择规则不随待评估的 m 改变。拟合搜索窗不能充当 m* 的支持证明。

对比较 j 和计划块 i，分数可写成

$$
s_{ij}(m)=\frac{(y_{ref,ij}-y_{cand,ij})(y_{ref,ij}+y_{cand,ij}-2m)}{R^2}.
$$

当 y_ref、y_cand、m 都在 D 时，两平方损失各在 [0,R²]，所以 s 在 [-1,1]，既有 clipping 在全 D 上恒等；失败计划块继续固定记为 -1，始终留在分母。于是每个比较的总体均值 theta_j(m) 是 m 的仿射函数。

先在两个固定端点 a、b 对 F=3 个比较同时建立六个单侧 Markov LCB，使用既定 alpha_score=0.04。若端点下界分别为 L_j(a), L_j(b)，对 lambda=(m-a)/(b-a) 定义 L_j(m)=(1-lambda)L_j(a)+lambda L_j(b)；六个端点事件同时成立时，这个插值对整个固定域 D 同时有效。若随机 target interval A 的边际覆盖满足 P(m*∈A)≥0.99，最终报告 min_{m∈A∩D} L_j(m)。评分事件与 target-set 覆盖事件不要求统计独立：union bound 给联合覆盖至少 1-0.04-0.01=0.95。空交集直接 abstain；若 A 是区间，线性下界的最小值只需检查 A∩D 的端点。

Paulin 的 Theorem 3.11, Eq. (3.26)（[原文 v5](https://arxiv.org/pdf/1212.2015v5)）对应的现有 helper 可作为保守起点：把事件家族设为 2F=6，alpha_score 仍为 0.04；当前实现因此从该项扣除 6*TV，并另扣既有的 2*TV 均值偏移。只有新版本明确证明六个 endpoint event 共用一个完整路径耦合事件、并在代码和 receipt 中实现该 joint bound 后，才允许将这项概率 TV 成本计一次。alpha_anchor=0.01 必须覆盖 target-set 的实际边际覆盖及任何 anchor-to-target 残余桥；端点插值不取消 candidate-blind E-reference 来源门，也不补齐 target correspondence、依赖、训练独立或授权。

文字/图诊断固定为：冻结 D 与失败口径 -> 六个固定端点 LCB -> 对全域线性插值 -> 叠加带覆盖保证的随机 A -> 取 A∩D 中最小下界 -> 三项均超过 0.05 才报告条件性排序。若绘图，应显示三条 L_j(m)、A 的覆盖区间、最小点和 0.05 门，并标出 P/V/F/A block 分母、source hash、TV 假设和 alpha 分账。该流程已由下文 endpoint helper v1 覆盖 affine endpoint/dense-grid 数值一致性、失败块 -1、六事件 alpha/TV 分配与依赖 target-set 输入的软件路径；尚未运行带已知边际覆盖 DGP 的 union-bound Monte Carlo 屏查。物理分母当前仍为 0/0/0/0；没有独立支持域和可信 target-set receipt 时维持 ABSTAIN、NOT_READY/UNCERTIFIED、physical_score=null，sealed inputs closed。

### 2026-11-30 固定域端点 Markov helper v1：软件边界已实现，覆盖仍未认证

将上节的方法候选落成版本化 CPU helper [`bounded_block_risk_endpoint_markov.py`](bounded_block_risk_endpoint_markov.py) 及[四项测试](../../tests/test_pion_bounded_block_risk_endpoint_markov.py)。输入为 `planned_blocks × F` 的 reference/candidate 预测、共同 target interval、事前固定 prediction domain、`R`、现有 Markov pseudo-gap/TV/anchor-shift 合同和 evidence receipt hashes；hash 只校验格式，不核验来源。helper 不读数据，始终返回 `confidence_coverage=null`、`certified=false`、`physical_score=null`。

验证关系为：对每个比较 `j`，在固定域两个端点计算完整 planned score 向量（失败块仍记 `-1`），交给现有 support-only Markov Eq. (3.26) reader，构成 `2F` 个单侧事件；其 endpoint LCB 在域内线性插值，再在 `A∩D` 两个端点取较小值。若真实 `m*∈D`，预测与失败 mask 不依赖被代入的 `m`，且 clipping 在全域 inactive，则总体均值及 endpoint LCB 均为仿射函数，端点事件同时成立就蕴含全域同时成立。随机集合 `A` 可以依赖 score 数据；不需要 score/A 独立，但必须另有 `P(m*∈A)≥1-alpha_anchor` 的**边际覆盖证明**。score 端的事件以 `alpha_score` 控制，联合下界仅能在所有 Markov、support、target correspondence 和来源假设成立时经 union bound 得到；本 helper 不验证这些假设。

**本次 CPU 合成诊断。**固定 seed `20261130`、planned blocks=`64`、valid=`63`、failed=`1`、`F=3`。测试刻意让 target interval 中心依赖 score-chain candidate 数组，dense 取 301 个 target 点；直接计算的 planned mean 与端点插值最大容差设为 `2e-14`，并检查插值 LCB 取交集端点最小值。alpha 记账为 `2F=6`、`alpha_score=0.04`、`alpha_anchor=0.01`、`alpha_total=0.05`、测试占位 `TV=0.0001`，故现有保守路由扣 `6×TV=0.0006`，stationary family-wise alpha=`0.0394`，半径 tail 项为 `log(2×6/0.0394)`；不会把六个事件压成一次 TV 支付。另测全失败 abstain、target-set 与固定域空交集、预测超域、域宽超过 `R` 和 TV 超预算拒绝。四项 focused tests 的实际结果记录为 **4 passed**；该测试只证明给定合成输入的数值路径与拒绝口径，不是对 `A` 的 coverage 模拟，也没有证明真实 chain/anchor assumptions。

可复核文字流：`冻结 D / R / candidate 与 planned failure mask -> 对 F 个 comparison 生成 2F 个固定端点 score 向量 -> 每个 endpoint 用 family=2F 的 Markov LCB（分别计 familywise TV 成本与 2TV 均值偏移）-> 在 D 内线性传播 endpoint LCB -> 只在获覆盖保证的随机 A∩D 上取最小值 -> alpha_score 与 alpha_anchor 以 union bound 合并 -> 任一证据缺失则维持 conditional/abstain`。本版本用 IEEE double 做分数、样本均值和 Markov 半径运算；插值最后一步向下舍入，但尚无全链路舍入误差证明，所以不将其当作浮点认证实现。若将来用于物理认证，须补保守数值误差预算/区间算术，并审查精确 support 与 clipping 条件。

PR #5 工作树全套 CPU tests 已复跑：收集的测试数 353，passed=353、failed=0、skipped=0，耗时 5.06 s；`git diff --check` 通过。这个分母是软件测试函数数，不是物理 block 分母。文字诊断已随 helper 与本节留档，因此不要求重复生成同一合成图；后续可选项是用具有已知边际覆盖率且与 score 样本相关的明确 DGP，另做 union-bound 覆盖屏查并生成图文报告。物理门仍需开放同一 immutable snapshot、`m*∈D` 支持证明、anchor target-set 边际覆盖、score/anchor 独立 chain receipts、candidate-blind reference bridge、`C/R` 上界和独立审阅。不得把本测试的依赖 target set 当作获覆盖 interval。没有这些新增来源时维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、物理 planned/valid/failed/abstained=`0/0/0/0`，sealed inputs closed。

### 2026-11-30 固定域端点法：同链依赖随机 target interval 的联合覆盖屏查

完成上节仍未运行的**新依赖类别**屏查，不重复既有 Markov gap 参数网格。脚本 [`bounded_block_risk_endpoint_dependence_screen.py`](bounded_block_risk_endpoint_dependence_screen.py)、[四项测试](../../tests/test_pion_bounded_block_risk_endpoint_dependence.py)、[协议与逐 replicate CSV](bounded_block_risk_endpoint_dependence_20261130_v1/protocol.json) 及[图文报告](bounded_block_risk_endpoint_dependence_20261130_v1/README.md)固定一个解析已知的 IID `Uniform(0,1)` score chain（`gamma_ps=1`）、`N=16,384`、`F=3`、端点 family=`2F=6`、`alpha_score=.04`、`alpha_anchor=.01`、`alpha_total=.05`。三个预测器的真 target 均设为 `m*=0.1`，其真实端点 contrast 由构造精确满足 `theta_j(0.1)=0.05`；因此对三个 comparison 的共同 release 是真值边界检验。

target interval 若覆盖真 target 则为 `[0.1,0.11]`，若不覆盖则为 `[1.8,1.9]`。dependent 方案的 miss flag 使用独立辅助均匀数，但其条件 miss rate 由同一链首个评分态决定：首态 high 的概率为 `.30`，对应 miss 率 `.02`；首态 low 时 miss 率为 `.0057142857`。因此解析边际 miss 概率恰为 `.30×.02+.70×.0057142857=.01`，同时 target-set 覆盖事件与 score 样本相关。另用独立 `Bernoulli(.01)` miss flag 作为对照。这个 interval generator 是直接已知边际的逻辑试验，**不是** anchor estimator，也没有用 anchor 样本或声称某种 anchor 区间有 99% coverage。

10,000 replicate 的结果：score endpoint family `10,000/10,000` 覆盖，Wilson 95% Monte Carlo 区间 `[.999616,1]`；dependent target interval `9,883/10,000` 覆盖，区间 `[.985997,.990228]`；联合覆盖亦为 `9,883/10,000`，同一区间；独立 interval 对照联合覆盖 `9,894/10,000`，区间 `[.987196,.991228]`。dependent 与 independent 边界误 release 分别为 `117/10,000`（Wilson `[.009772,.014003]`）及 `106/10,000`（`[.008772,.012804]`）；前者 117 次全是 target interval 漏覆盖，score family 没有经验欠覆盖。经验覆盖是这一个 synthetic DGP 的 Monte Carlo 频率，不是理论 coverage certificate；该方法承诺仍来自两个边际事件经 union bound 给出的至少 `1-.04-.01=.95`，不需二者独立。

同链依赖也由条件漏覆盖率显式呈现：首态 high 时经验 miss=`.02372`，首态 low 时 `.00646`，设计值分别 `.02` 与 `.005714`；相较 independent interval，这证明屏查中随机集合确实使用了 score path 信息。helper 对 3 条 2,048-block 原始 IID path 的端点均值、半径下界和最终 interval-uniform LCB 与向量化 oracle 最大差为 `5.55e-17`（容差 `2e-14`）。诊断图并列呈现 coverage/Wilson Monte Carlo 区间、真 risk、median endpoint LCB、0.05 门和 covered/missed target interval。planned/valid/failed/abstained 分母：replicates=`10,000/10,000/0/0`，共同 chain states=`163,840,000/163,840,000/0/0`，三比较 score evaluations=`491,520,000/491,520,000/0/0`；物理 score blocks=`0/0/0/0`。报告 manifest 的 **10/10 payload hashes** 与 **5/5 source snapshot hashes** 匹配。

四项 focused tests 通过；PR #5 全套 CPU suite **357 passed**，`git diff --check` 通过。本屏查验证的是：给定固定域端点事件有效、target interval 的边际覆盖率确实有独立论证时，endpoint uniform bound 可容许 A 依赖 score 样本；helper 本身仍不会验证边际覆盖收据。实际物理端仍缺 open/calibration immutable source、anchor map/support 与真实边际覆盖、score-chain gap/初律 TV、target-to-E correspondence、`C/R` common-bias bound 和独立审阅。下一步不再重复该 synthetic DGP；只在这些开放数据/receipts 到位后运行同源报告，或继续 Optimize/Wilson 中可由当前 CPU/source 条件完成的独立方法边界。Pion 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed data closed。

### 2026-11-30 exact-geometry literature leads: metadata found, raw source gate open

A targeted public-source search found three published quenched SU(3), plaquette-action studies at `beta=6.0` that report mainly or exactly `16^4` volumes. Ueda et al. report periodic boundary conditions, 100 gauge configurations, and parallel-translated Wilson-loop averages within each configuration; their Q\bar Q basis uses APE links with `alpha=2.3` and `N_smr=0,8,16,24` ([manuscript](https://inspirehep.net/files/ed776755d1f0c5cb86b679a24a741d5c), methods/results pp. 5–6). Allés et al. report 150 configurations, 150 sweeps between saved configurations, every sixth sweep a heat-bath update, and 1,000 thermalization sweeps; these fields were used for Landau-gauge gluon Green functions ([Fermilab paper](https://lss.fnal.gov/archive/1997/pub/fermilab-pub-97-169-t.pdf), §2.1).

| Lead | What it supports | Why it does not close this Pion gate |
|---|---|---|
| Ueda et al., `16^4, beta=6.0`, 100 configs | Exact published geometry/action/BC and a Wilson-loop matrix methodology | The public manuscript gives aggregate results, not captured raw gauge bytes, per-config correlator arrays/IDs, PP/A4P correlators, an independent anchor chain, or a common-bias/support receipt. Its APE operator study is not the Pion source package. |
| Yamamoto, `16^4, beta=6.0`, 500 configs | Quenched SU(3) plaquette action, mainly `16^4`, translational averages and jackknife; APE-smeared Wilson-loop/static-potential methodology ([arXiv:0906.2618](https://arxiv.org/abs/0906.2618), §4) | No per-config raw files/IDs/hashes, PP/A4P correlators, independent anchor chain or common-bias/support receipt; this pure-gauge Wilson-loop study is not a Pion fermion source. |
| Allés et al., `16^4, beta=6.0`, 150 configs | Published chain cadence and thermalization metadata for one historical pure-gauge run | No raw configuration package or Pion fermion correlators were identified in the searched source pages; Landau-gauge gluon observables do not provide the required PP/A4P reference or anchor scalar. |
| JLDG/ILDG and DESY shared-data listings | Bounded catalogue coverage check | JLDG's current public page lists seven full-QCD datasets; the historical DESY list includes `16^3x24`, `16^3x32`, `16x39`, and `24x39`, not the target `16^4` ensemble ([JLDG catalogue](https://www.jldg.org/ildg-data/index.html), [DESY listing](https://www.desy.de/user/projects/Lattice/SharedData.html)). This is not a claim that no other archive exists. |

The current result is a literature/provenance lead, not an anchor or reference receipt. Do not digitize ensemble-averaged plots or infer per-configuration coverage from paper-level means.

Text flow: `published metadata -> exact-geometry candidate identified -> raw archive path / IDs / hashes not captured -> no same-snapshot PP/A4P + independent anchor chain -> source gate remains planned/valid/failed/abstained = 1/0/0/1 -> ABSTAIN`.

Next execution package: if a raw release becomes available through an already authorized route, capture gauge-file bytes and QCDml/run metadata first; verify `16^4`, plaquette action, `beta`, BC, configuration/trajectory IDs, saved-state cadence, and checksums; then require per-config PP-even/A4P-odd correlators plus a separately sourced anchor chain and the existing target-map/`C/R` evidence. Keep all rows and invalid states in the denominator, and generate the existing block-scalar trace, dependence/coverage, and bias-envelope figures. Do not contact data owners or substitute paper summaries without user authorization. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

### 2026-11-30 理论输入冻结：随机 target set 可依赖评分链，全支持 Dirac 逆算子界不可用

**目标：**固定 anchor 与 bounded-score 可接受的依赖条件；**输入：**当前 `kappa=0.14`、`t_boundary=-1`、`D=[0.1,3.0]`、`R=2.9`、`F=3` 及既定 `alpha_score=0.04, alpha_anchor=0.01`；**交付：**可执行的 target-set 联合界和一个排除全 Haar support uniform-resolvent 路线的反例；**完成判据：**新数据仅在 target support/coverage、逐分数有界性和实际链依赖收据齐备后才可进入门控。

**依赖决定。**固定域端点法可作为 bounded block-score 的后续主实现：预测值、候选选择规则和计划失败掩码在代入 `m` 时固定；六个端点 LCB 对整个 `D` 同时有效；随机 target set `A` 须有 `P(m*∈A)≥0.99` 的边际覆盖。若**完整未裁切的** `A` 每次都满足 `A⊆D`，则覆盖事件 `m*∈A` 已同时推出 `m*∈D`，不再需要单独的 `m*∈D` 支持收据；若 `A` 越出 `D`，整项 `ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN`，不得只取交集以掩盖覆盖缺口。满足前述条件时，`A` 可以依赖 score 样本，score 端和 target-set 端只用 union bound 合并为至少 `0.95` 的覆盖。这里的概率结论不取消 candidate-blind E-reference 的来源/选择规则，也不允许同链自适应训练未经条件化或增广链证明。若 `A` 已直接覆盖物理 `m*`，不另付同一桥的 `C`；若它只覆盖 surrogate `mu`，必须把经证明的 `|mu-m*|≤C` 传播进 `A⊕[-C,C]`，并把随机 `C` 的覆盖事件纳入 anchor 的 `0.01`，或对每个分数下界一次性扣除最坏位移 `2C/R`。当前 helper 的端点 family 是 `2F`，所以当前保守概率成本是 `2F×TV=6×TV`（`F=3`），另扣有限计划均值偏移 `2×TV`；不是 `6F×TV`。同一完整评分路径若有路径级 TV 收据，可将**联合端点失败事件**的概率转移只付一次 `TV`，但若目标是非平稳有限计划均值仍统一扣 `2×TV`。未经新版本 joint-path 证明和 reader 改动，维持现有保守记账。

**全支持反例。**标准四维 Wilson Dirac 算符在当前 `kappa=0.14`、时间反周期边界下没有正的全规范场 Haar-support 奇异值下界。取空间常量 links
`U_x=diag(exp(i theta sigma_1),1)`、`U_y=diag(exp(i theta sigma_2),1)`、`U_z=I`，时间 link `U_t=diag(exp(-i p_t) I_2, exp(2 i p_t))`，其中 `cos(theta)=11/14`、`p_t=pi/16`。这些是 `SU(3)` links；反周期最低时间模由 `U_t` 抵消。在零空间动量和前两颜色子空间，Wilson 矩阵的标量项为 `1-2*kappa*(2+2*cos(theta))=0`，其余项正比于 `gamma_x⊗sigma_1 + gamma_y⊗sigma_2`。两项是可交换的 Hermitian involutions，两个相反本征值扇区非空，故和有零模，`sigma_min(D_W)=0`。有限 `beta` 的 Wilson gauge 密度在这个有限格点配置的任意开邻域为正，连续性因此给出 `ess inf sigma_min=0`。这排除了依靠全 support `||D_W^{-1}||` 上界证明 propagator feature 有界的方案；它本身不证明当前 `PP/A4P` score 发散，因为 source 对近零模的耦合及归一化还要单独审计。

**剩余可行路径。**针对实际 score 证明 feature-specific 的确定性 support 或可积尾界；或者保持预先冻结的 score clipping 与失败块 `-1` 规则，同时用独立证据界定 clipping/solver-failure 对目标的偏差。没有这些界时，对近奇异/失败配置保留计划分母并 `ABSTAIN`，不得把 finite-sample 成功反推为全支持有界。可接受的链证明包括经审计的 `m`-step `L2(pi)` contraction 加真实初态 warm-start，或更强但可直验的全状态 minorization `P^m(x,.)≥epsilon*pi(.)`；后者给出 `||P^m-Pi||_2≤1-epsilon` 和最差初态 TV 衰减 `(1-epsilon)^floor(n/m)`。二者都必须来自真实 updater/保存节奏，不能由配置间距、ESS 或合成 gap 填值。

文字诊断：`open immutable PP/A4P + anchor bytes -> 固定 candidate-blind map/support -> 对 D 两端生成 2F 个 LCB -> 边际覆盖的 A (允许依赖 score) -> 物理 target 或 surrogate+C bridge -> A∩D 的最小下界 -> P/V/F/A 与 source hashes；任一 support、coverage 或链证明缺失则 ABSTAIN`。建议的图同时画三条 `L_j(m)`、`A⊕[-C,C]`、`0.05` 门和近零奇异值/失败率尾部；图中的后者只描述实测 snapshot，不替代全支持定理。当前没有可读的 S16T16 bytes：本地 `/data/jinchen/ensembles/S16T16` 缺失，`curl -I https://qcd.nersc.gov` 在本 host 因 DNS `Could not resolve host` 失败；公开 MILC slide 将 Gauge Connection 描述为 “moribund” ([slide](https://indico.hiskp.uni-bonn.de/event/40/contributions/857/attachments/331/562/MILC_Configurations_Gottlieb.pdf), lines 11–13)。这只说明本轮旧入口不可用，不证明其他 archive 全不存在。Pion 的物理分母仍 `0/0/0/0`，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 理论依赖补充：目标集合包含域门与正谱 overlap-floor 桥

这两条替代只放宽定理输入形式，不改变物理状态，也不伪造链或参考收据。

**目标支持由覆盖集合推出。**新 reader 版本可直接要求输入的完整 anchor/bridge 集合 `A*=[a*,b*]` 满足 `[a*,b*]⊆D=[0.1,3.0]`；若不满足就弃权。若独立审阅的 anchor 事件给出 `P(m*∈A*)≥0.99`，则同一事件立即推出 `m*∈D`，省去额外 deterministic support 收据及 alpha；`A*` 可以依赖 score path，因为 score 的六端点事件已对固定 `D` 同时成立。`A*` 必须已包含所有 anchor 与 common-bias `C` 不确定度，不能在 helper 内截断。诊断图分画“全含域→继续、部分越界→弃权、完全脱域→弃权”，并列覆盖收据、三条端点下界和完整失败分母。

**以 ground-overlap 下限和二阶谱矩代替高激发能量硬上界。**对正周期 PP 谱 `C(t)=Σ_n a_n cosh(E_n(8−t))`，令 `X_n=cosh(E_n)`，以 `t=4` 的正谱权重归一化；若总 ground-state weight `p_0≥η>0`，则 `r=E[X]`、`v=E[X²]` 满足 `|X_0−r|≤sqrt((1−η)/η · (v−r²))`，同时 `1≤X_0≤r`。可由同时 PP mean box `C2…C6` 保守传播：

```text
r = (C3+C5)/(2 C4)
v = (C2+2 C4+C6)/(4 C4)
r_L = (C3_L+C5_L)/(2 C4_U)       r_U = (C3_U+C5_U)/(2 C4_L)
v_U = (C2_U+2 C4_U+C6_U)/(4 C4_L)
s_U = sqrt((1-eta)/eta * max(0, v_U-r_L^2))
cosh(E0) in [max(1, r_L-s_U), r_U]
E0 in [acosh(max(1,r_L-s_U)), acosh(r_U)]
```

要求所有 `C4` 下界严格正、`r_L≥1`、moment box 与正谱可行；空可行集只触发 abstain，只有覆盖、模型和优化都能证明时才可作 GOF rejection。这里 `eta` 是**同一 t=4 正谱归一化下**可审计的 ground-weight floor，不是拟合振幅点估计。它可替代“全激发态质量上界/逐态最小 gap”这一类依赖，但仍要有同时 feature mean box 的支持或尾界、真实链覆盖与 overlap 收据；所得区间仅识别同一 anchor ensemble 的 PP ground mass，到独立 E-chain PP/A4P `m*` 的 bridge 仍须另审。若无法给 `eta`，回退到现有 `[0, acosh(r_U)]` 宽集合，不硬收窄。图画 `r_L/r_U`、`v_U`、`eta` 和 ground-mass identified interval，旁边标记 `C/R=0.01` 与目标区间宽度。

**无确定性 feature support 时的尾矩备选。**若原 feature `Y` 不能证明有界，预先固定 `C_tau(Y)=clip(Y,−tau,tau)` 并有独立可审的 `E|Y|^p≤M_p`（`p>1`），则 `|E Y−E C_tau(Y)|≤M_p tau^(1−p)(p−1)^(p−1)/p^p`。可对有界截断 feature 建 Markov confidence box，再按该 bias 展宽后进入正谱识别集；`M_p`、`p`、`tau` 必须事前冻结，不能由样本最大值推断。文字/图诊断为 `tau -> bounded-chain radius + tail-bias -> C2…C6 moment box -> overlap-floor spectrum interval -> independent E-reference bridge`；没有尾矩收据则拒绝该路线。

### 2026-11-30 overlap-floor 与 target-domain 的 CPU reader 落地

将上面的两条可选数学路径实现为 fail-closed CPU reducers。`endpoint_uniform_markov_score_lcb(...)` 升至 v2，要求调用者明确选择 `external_mstar_domain_receipt` 或 `coverage_interval_subset_of_domain`；第二种策略只有在完整 target interval `A*` 包含于固定 `D` 时才计算，部分越界或完全脱域均以 `ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN` 返回，禁止裁切后继续。依赖 screen 改用完整包含策略；旧历史 snapshot 不重写。

`propagate_ground_mass_second_moment_interval(...)` 和五维 Markov-box adapter 接入 `C_fold_2…C_fold_6`，按 `r=E[cosh E]`、`v=E[cosh² E]` 传播同一 `t=4` 正谱权重下的 ground-overlap floor。reader 会将宽矩间隔与物理约束 `r≥1,v≥1` 求交；当 raw `r_L<1` 时不因低置信下界便直接拒绝。浮点 log-moment gap 增加保守 roundoff inflation，避免把极小正方差当作零并虚增 ground-mass 下界。它只输出 same-ensemble PP ground-mass identified interval；`eta`、联合 C2–C6 coverage 和独立 E-reference bridge 仍是调用方假设/缺项，不设 `certified` 或 `physical_score`。

数值文字流：`固定同链 C2…C6 features + 同时 Markov mean box -> r/v box 与 r≥1 物理锥 -> reviewed eta 的方差不等式 -> PP ground-mass interval -> independent PP/A4P E-reference bridge（未闭合则不评分）`。target-domain 文字流：`固定 D 与完整 A* -> A*⊆D ? -> 是：沿既有 2F 端点 LCB 插值；否：全比较集合 abstain -> union-bound coverage/status`。定向 CPU 回归 **15 passed**（spectral interval + endpoint Markov）；PR #5 全套 CPU 回归 **363 passed**，`git diff --check` 通过；测试只验证解析 two-state spectrum、弱 overlap floor 的包含性/区间变宽、宽 box 的物理锥求交、空正谱集合拒绝、冻结 C2…C6 顺序和 target-domain 越界弃权。

下一步只接获准 open snapshot：锁定 C2…C6 的 per-configuration feature/source bytes、逐 feature deterministic support 或事前尾矩 receipts、独立可审的 `eta` overlap floor 与该 anchor chain 的 gap/TV；随后由同一 snapshot 构建联合 Markov mean box。另需独立 E-chain PP/A4P `m_star` bridge 与 common-bias `C`。没有这些 receipts 时，此 reader 的数学候选不会给出可用物理分数；Pion 继续 `NOT_READY/UNCERTIFIED`、物理分母 `0/0/0/0`、`physical_score=null`，sealed inputs closed。


### 2026-11-30 optional whole-path initial-TV route for the six-endpoint score family

A new opt-in parameter `initial_law_tv_scope="shared_full_path"` was added to both time-varying Markov reducers. The existing default remains `per_endpoint`, preserving the v2 calculation and old artifacts. For fixed endpoint score maps applied to one immutable scored path, a post-burn-in initial-state TV bound `delta` transfers to the entire path law by the Markov-kernel data-processing inequality. The union of all `2F=6` endpoint failures is one event under that path law, so the conditional stationary-family budget can be `alpha_stationary=alpha_score-delta` rather than `alpha_score-6*delta`; the Markov radius still uses family size six. The separate finite-plan mean-target correction remains `2*delta` because scores lie in `[-1,1]`.

The opt-in route requires a `whole_path_tv_receipt_sha256` and still reports `certified=false`, `physical_score=null`. A hash-shaped string only binds a caller-supplied receipt; it does not prove that all endpoint maps use the same saved IDs, initial state, updater, schedule, or immutable bytes. The receipt must establish those properties and that candidate/score selection was frozen before the scored path. If endpoint scores use multiple chains, different saved IDs, adaptive fitting, or different initial-law bounds, retain the per-endpoint payment or supply a separately proved joint-law bound. No v2 report or frozen TaskSpec was rewritten.

Text diagnostic: `one saved scored path -> frozen six endpoint functions -> initial state TV delta -> path-law TV delta -> one union-event payment -> stationary alpha 0.04-delta -> Eq.(3.26) six-family radius -> subtract finite-plan 2*delta and anchor C/R -> conditional LCB`; the legacy route is shown beside it as `familywise TV cost 6*delta, same 2*delta mean shift`. The targeted varying-Markov suite passed **31 tests** and the full PR #5 CPU suite passed **367 tests in 5.56 s**. Tests compare the two alpha ledgers and resulting radii, reject a missing/malformed full-path receipt, verify the mean-shift term is unchanged, and retain the default per-endpoint behavior. These are formula/API tests, not a coverage experiment or evidence for a real updater. The physical anchor/E-reference, score feature support/tails, gamma/TV receipt, and independent review remain open; Pion stays `NOT_READY/UNCERTIFIED`, physical denominator `0/0/0/0`, `physical_score=null`, sealed inputs closed.

### 2026-11-30 gpt-6.2-sol 理论复核：联合放行 IUT 与全局 minorization 停止规则

**可选的 decision-only intersection-union test。**当前六端点同时带路线继续负责“对整个 `D` 输出三条可解释 LCB 曲线”。若目标仅是一次联合放行声明，可评估一个更有功效的 IUT：对每个固定 comparator `j` 和固定参数 `m`，使用 pointwise 单侧 `alpha_score=0.04` 的 score lower bound `L_j(m)`；若完整 target set `A*⊆D` 且 `min_{m∈A*} L_j(m)>0.05` 对全部三个 comparator 成立，则通过三基线联合命题。Frequentist 的真 `m*` 是固定参数；若复合原假设下某个事前确定的 `j0` 满足 `μ_j0(m*)≤0.05`，在 `m*∈A*` 上述联合通过事件必然包含“在这个固定 `(j0,m*)` 点误拒”的事件，故概率不超过 `.04`；再加 anchor set miss 的 `.01`，联合误放行上界为 `.05`。这不要求 `A*` 与 score 路径独立，但仍要求 anchor coverage 本身可审、候选/失败掩码事前固定、完整 `A*` 不被事后 clip，且保留有限计划目标 correction `2*TV` 和 candidate-blind E-reference contract。

该 IUT **只支持“三条比较均通过/弃权”的联合 decision**，不提供每条曲线对整个域的 simultaneous LCB，也不得把点位 LCB 画成整域覆盖带。下一 executor 用固定真值对照现有六端点方法：逐个 comparator 的单真 null、多个 null、靠近 `.05` 门槛、同路径且依赖 score 的随机 `A*`、越界 A*、固定失败惩罚；图中并列两条 alpha ledger、联合 false-release rate、功效、`A*` 与三条点位 LCB，并列 planned/valid/failed/abstained。只有在这些测试验证 subset 论证的实现路径后，才考虑把它作为新的 decision schema；旧六端点报告不重写。

**全局 minorization 不能替代实际 chain receipt。**若 updater 确实是精确 SU(3) 单链 heat-bath sweep，可从单链接 conditional density 推导一个覆盖整个状态空间的正 minorization；但在 `16^4, β=6` 的粗界量级为 `exp(-17,694,720)`，完全没有实际功效。它不能替代现有 `gamma_ps≥0.20`、initial TV `≤0.001` 的依赖门，也不能从 HMC/subgroup update 自动推出。文字流程须显示“精确 updater 假设 → uniform minorization 常数极小 → 不能放行实际 coverage → 继续要求真实 updater contraction/warm-start 或其他可审 gap/TV receipt”，不要把正概率常数写成链已混合。

本节只收录理论候选和停止规则，没有 anchor/score bytes、真实 updater 或 coverage receipts；Pion 仍 `NOT_READY/UNCERTIFIED`、物理 denominator `0/0/0/0`、`physical_score=null`，sealed inputs closed。decision-only IUT 的 CPU 实现及一组独立 synthetic calibration 已在下节完成；该比较不改变六端点同时带对全域报告的职责，也未把 synthetic 结果升级为真实 coverage。不得只因理论降低 alpha 乘数就改写 primary physical score。

### 2026-11-30 decision-only IUT：联合放行与六端点同时带的合成对照

将上节的 IUT 候选实现为 [`bounded_block_risk_iut.py`](bounded_block_risk_iut.py)。它只回答“三项预先指定比较是否全部超过阈值”，每个固定 comparator/目标点使用 `alpha_score=0.04`、`family=1`；若真实固定 `m*` 落在完整 `A*⊆D` 且三项端点 lower envelope 都通过，则对任一事前固定真 null comparator 的 joint false-release 界为 `alpha_score + alpha_anchor = 0.05`。证明只依赖事件包含：anchor 覆盖时联合放行蕴含固定 `(j0,m*)` 点误拒；因此 `A*` 可依赖 score path，不需要错误地假设两条链独立。`A*` 必须完整包含于支持域，当前 anchor coverage、candidate-blind E-reference、block gap/TV、失败分母和 authority receipts 仍由调用方证明；helper 只检查输入/hash 格式，不认证证据。端点分数关于目标 affine 且 Markov 半径/惩罚目标无关，所以两端点 lower envelope 支持这项 decision-only 论证；它没有生成同时置信带，不能替代六端点 primary helper 的全域曲线。

合成诊断包为 [`bounded_block_risk_iut_20261130_v3/README.md`](bounded_block_risk_iut_20261130_v3/README.md)，并附 [图](bounded_block_risk_iut_20261130_v3/coverage_and_power.png)、完整 replicate CSV、protocol/source hashes、artifact hashes。协议使用 seed `20261130`、每种情景 10,000 replicates、每 replica 16,384 个 IID Bernoulli blocks、`gamma_ps=1`、`TV=0.001`；anchor miss 率按首个 score state 条件化，但边际按构造为 0.01。边界 null 的第一 comparator 恰等于门槛 0.05：IUT 与六端点路线上均观察到 `0/10,000` 次 joint release（单个 synthetic DGP 下 Wilson 95% 上限各为 `0.000384`）。联合 alternative 三项真均值为 `[0.11,0.20,0.225]`：IUT 释放 `9,895/10,000=0.9895`（Wilson95 `[0.98731,0.99132]`），六端点路线释放 `131/10,000=0.0131`（Wilson95 `[0.01105,0.01552]`）。后者更保守是因为保留了对整个固定域的同时保证；功效数值不能脱离各自 estimand/保证强度解释。采样 anchor coverage 分别 `0.9908` 和 `0.9895`，与构造的 0.99 边际概率存在有限 MC 波动。

文字诊断：`一个固定 scored path -> 依赖该 path 的 marginal-99% A* -> 对每个 comparator 计算 A* 两端 pointwise LCB (family=1) -> affine lower envelope -> 三项全过才 IUT release`；对照为 `同一固定域 -> 六端点同时事件 -> 全域 LCB -> 三项全过才 release`。生产软件 reader 对直接 oracle 的状态一致，radius 分别为 `0.0489156` 与 `0.0611581`；定向 IUT/endpoint/varying-Markov 回归为 **43 passed**。PR #5 全套 CPU 回归 **373 passed in 5.40 s**；`git diff --check` 通过。新测试另在临时目录重建诊断，校验 source/artifact hashes 与计划分母。

**证据边界：**这是一个 IID synthetic DGP 的 Type-I stress 与 power 诊断，不是一般有限样本校准或覆盖证明；10,000 次未观察到 false release 不会替代解析界的真实条件，也不能认证实际 score-chain `gamma_ps`/初始律 TV 或 anchor 的 99% 边际覆盖。无生产 Pion measurements（planned/valid/failed/abstained=`0/0/0/0`）、无 GPU/QUDA、`physical_score=null`。Pion 继续 `NOT_READY/UNCERTIFIED`，sealed data closed。后续只需独立审阅 IUT 的事件包含与应用前置条件，并在获准的实际 anchor/score receipts 到位后按真实路径重算；不要重复本 synthetic seed/DGP 扫描，也不要删除六端点全域报告路线。

### 2026-11-30 anchor / common-bias 依赖的解析输入

本节补足可审理论输入，不把它们当作已有测量。冻结合同仍用 `D=[0.1,3.0]`、`R=2.9`、`F=3`、`alpha_score=.04`、`alpha_anchor=.01`、anchor 计划 `n_A=4000`、`gamma_A>=.20`、burn-in 8、post-burn-in `TV<=.001`、`C/R<=.01`；这些是方法设计默认值，不是当前链的已验证 gap、TV、覆盖或 common-bias 收据。

**随机 target set 与 IUT 的事件逻辑。** 若完整 target set `A*` 每次满足 `A*⊆D` 且独立审计给出边际 `P(m*∈A*)>=.99`，在 `A*` 上三个 comparator 的 pointwise lower envelope 都高于 `.05` 时可做联合 pass/abstain IUT；固定的真 `(j0,m*)` null 下，`m*∈A*` 时联合放行蕴含该点误拒，因此 score 误拒概率最多 `.04`，再加 anchor miss `.01` 得到 `.05`。`A*` 可以依赖 score path；该推导不假设两链独立。若完整 `A*` 越出 `D`，整个 IUT abstain，不能事后裁切。IUT 只给“三项全部通过/弃权”，不得当作整个 `D` 的同时置信带；六端点路线仍负责全域曲线。若 `A*` 覆盖 surrogate 而非 candidate-blind E-reference 的物理 `m*`，必须给同一目标的 bridge；所有 map/clipping/target bridge 的绝对偏差并入一个总 `C/R<=.01`，不重复计同一 bridge，也不从模型拟合误差中静默取值。

**anchor 的可执行统计桥。** 对正周期 PP correlator
`C(t)=sum_n A_n cosh[E_n(8-t)]`，取 `X=cosh(E_n)`、`t=4` 下相同谱权重 `w_n∝A_n cosh(4E_n)`，令 `r=E_w[X]`、`v=E_w[X²]`。若 anchor receipt 证明 ground weight `w_0>=eta>0`，则 `1<=X_0<=r` 且

```text
r-X_0 <= sqrt((1-eta)*(v-r^2)/eta).
```

这是由 `Var_w(X)>=w_0/(1-w_0)*(r-X_0)^2` 得到的充分界。因而可用同一 immutable anchor snapshot 上 `C2...C6` 的同时 mean boxes 构造 `r/v` 区间，再与物理 `m*` 的独立 candidate-blind E-chain PP-even/A4P-odd bridge 相接。它需要 `eta` 的**独立 overlap 下界**、正谱与归一化相同的证明、完整 Markov `gamma/TV` 事件；不能从 D 开发样本拟合、观察到的最小振幅或 profile 图估 `eta`。已有全 Haar support 的 `D_W^{-1}` 统一界被精确零模反例排除，不能靠普适奇异值下界补此输入。

**若 feature 只可用尾矩控制。** 假设实际每个固定 anchor feature 满足 `|Y|<=A sigma_min(D_W)^(-k)`，且同一 anchor 平稳律有 `P(sigma_min<=s)<=K s^nu`（`0<s<=s0`），则对 `q=kp<nu`，正确的层饼上界为

```text
E|Y|^p <= A^p * [s0^(-q) + K*nu/(nu-q)*s0^(nu-q)].
```

第一项控制 `sigma>s0`，第二项控制近零尾的完整截断逆矩；不能漏掉尾端的 `K*s0^(nu-q)` 边界项。固定 winsorization 阈值 `tau` 后，clipping bias 满足
`|E[Y]-E[sign(Y) min(|Y|,tau)]| <= E|Y|^p * tau^(1-p) * (p-1)^(p-1)/p^p`。由 moment upper 解出 `tau` 使这个 deterministic bias 进入总 `C/R<=.01` 预算；剩余 map/target bridge 预算需分别列示。所有 `A,k,p,K,nu,s0` 必须由实际 Dirac feature 推导和独立 tail receipt 支持；没有这些参数时不得数值化 clipping correction。

**CPU 可补内容与数据门。** 新 synthetic 图/文本应并列 exact two-state ground overlap `eta`、`r/v` boxes、analytic `X0` envelope；尾矩 route 再画 `nu-kp` 接近 0 时 moment bound 发散及对应 clipping-bias 上界；负控包括弱 `eta`、`nu<=kp`、pilot/feature 路径错配、target set 越界和失败块保留。数据流：`同 snapshot C2...C6 + frozen feature map -> anchor-chain gamma/TV + r/v family box -> eta 或 sigma_min-tail receipt -> PP target bridge -> total C/R ledger -> IUT only 或全域 endpoint CI`。目前只有公式和历史 synthetic 诊断，没有可代入的实际 `eta`、tail constants、同快照 E-reference 或 updater receipt；物理 denominator 仍 `0/0/0/0`，Pion=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。下一 agent 应先复核该 anchor 公式与尾矩常数，再在获准 open snapshot 上封装输入；缺值一律明确 abstain，不用文献汇总或 D-chain fit 填补。

### 2026-11-30 ground-overlap / small-eigenvalue tail 解析诊断完成

按上一节 CPU 任务新增 [`anchor_ground_overlap_tail_diagnostic.py`](anchor_ground_overlap_tail_diagnostic.py) 和[图文报告](anchor_ground_overlap_tail_20261130_v1/README.md)，另有[敏感度图](anchor_ground_overlap_tail_20261130_v1/overlap_tail_sensitivity.png)、CSV、protocol/source hashes 与 artifact hashes。图左用 exact positive two-state PP spectrum `m=(0.15,0.90)`、`t=4` 权重 `(0.70,0.30)`；图右固定**纯示例** envelope `A=1,k=1,p=2,s0=1,K=.01` 扫 `nu-kp`。

弱 floor `eta<=.60` 时 lower mass endpoint 仍为 0；假定正确 floor `eta=.70` 给 conditional identified set `[0.150000,0.519156]`，宽度 `0.127295 R`，可见即使精确 moment 也不能只凭 overlap floor 获得窄 anchor。故意错误的 `eta=.75` 给 `[0.228474,0.519156]`，排除已知 toy truth `m0=.15`；helper 无法验证 `eta`，必须将其作为独立覆盖 receipt，不能用同一 correlator fit 挑选。

尾矩 sensitivity 在 `nu=kp=2` 弃权；`nu=2.01` 时 `M_2<=3.01`，若将整个 `C/R=.01` 预算都分配给 clipping bias，则 `tau>=25.9483`，并且 `tau=10` 的 bias upper 为 `.07525`；`nu=6` 时相应 `M_2<=1.015`、`tau>=8.75`。这些值完全由声明的示例 envelope 计算，不是 Dirac 小奇异值测量；其他 map/target bridge 会进一步收紧 clipping 预算。共 16 个 formula cells：P/V/F/A=`16/14/0/2`，物理证据分母仍 `1/0/0/1`。

新诊断测试 **1 passed**，PR #5 全量 CPU tests **374 passed in 6.19 s**；报告 source/artifact hashes 后验复核匹配。文字流程：`同 snapshot C2...C6 -> r/v box -> 独立 eta 或 sigma_min-tail receipt -> ground-mass set / clipping bias -> candidate-blind E-reference bridge -> common-bias ledger -> 否则 ABSTAIN`。这次完成的是可复现的边界敏感度和错误 overlap 假设负控；没有改变任何物理合同输入、anchor coverage、target bridge 或授权状态。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一位 Pion agent：**复核图中 `eta=.75` 负控及 `nu→kp` 发散公式，然后等待真实 open anchor snapshot 的正谱 `C2...C6` 同时箱、独立 `eta` receipt 或 score-feature-specific `sigma_min` tail receipt、`gamma/TV`、candidate-blind E-reference 与总 `C/R` bridge。输入到位时把真实 bytes 绑定 exporter、feature map、config IDs 和 hashes 后运行 reader；任一 receipt 缺失就保留 `ABSTAIN/NOT_READY`。不得用这份 exact toy 的 `eta` 或 tail envelope 填入物理合同，也不重复同一 sensitivity grid。


### 2026-11-30 overlap / tail-bound 独立公式复核

按现有 `C2...C6` 归一化重算了两条边界。正谱 `C(t)=Σ a_n cosh(E_n(8−t))` 下，`w_n∝a_n cosh(4E_n)` 使 `(C3+C5)/(2C4)=E_w[cosh E]`、`(C2+2C4+C6)/(4C4)=E_w[cosh² E]`；分组方差恒等式给 `Var_w(X)≥w0/(1−w0)(r−X0)²`，因此 floor `w0≥eta` 传播的方向为 `X0≥r−sqrt((1−eta)/eta*(v−r²))`。在精确 toy `w0=.70` 中，`eta=.70` 的下界恢复 `m0=.15`，而 `.75` 不是保守性强弱的问题，是违反前提；reader 返回的 `.228474` 下端排除已知真值，应该弃权。

尾矩式将 `sigma>s0` 的部分界为 `s0^(−q)`；小特征值部分的 layer-cake 有边界项 `K s0^(nu−q)`，加积分项 `K q/(nu−q) s0^(nu−q)` 后正好得到 `K nu/(nu−q) s0^(nu−q)`。当 `nu↓q` 时该项按 `1/(nu−q)` 发散；`nu≤q` 时此 envelope 不给有限 `p` 阶矩。对 winsorization，`|Y−clip_tau(Y)|=(|Y|−tau)_+`，而 `sup_{z≥1}(z−1)/z^p=(p−1)^(p−1)/p^p`，所以 clipping bias 系数方向和幂次均正确。

新增独立公式回归 [`test_pion_anchor_overlap_tail_theory_audit.py`](../../tests/test_pion_anchor_overlap_tail_theory_audit.py) 用直接两态谱重新构造 `C2...C6`，固定核对 `.70/.75` 两个下界；并用闭式值复核 `nu=2.01` 的 `M2=3.01`、`tau=10` clipping bias `.07525`、全 `C/R=.01` 分配时 `tau=25.9483`，以及 `nu=2.0001` 的快速发散。此处文字流为：`正谱 t=4 权重 -> r/v 是 X/X² 矩 -> eta premise -> 方差分解 envelope -> 检查 known truth 是否被假 floor 排除；sigma_min tail -> 完整 layer-cake 边界项 -> nu>kp -> clipping sup 常数 -> common-bias budget`。该复核确认的是代数与既有 toy reader 一致；新增审计测试纳入 PR #5 全量 CPU suite 后 **376 passed in 6.79 s**，`py_compile` 与 `git diff --check` 通过。不认证真实 `eta`、`A/k/p/K/nu/s0`、Markov coverage 或 E-reference bridge；Pion 仍 `NOT_READY/UNCERTIFIED`、physical denominator `0/0/0/0`、`physical_score=null`、sealed inputs closed。


### 2026-11-30 新增 `16^4, beta=6.0` 线索不匹配 `kappa=0.14` Pion reference

补充核对 [Yamamoto, Suganuma, Iida, arXiv:0806.3554](https://arxiv.org/abs/0806.3554)：文章报告 quenched standard plaquette `beta=6.0`、periodic `16^4`，但 fermion action 为 O(a)-improved Wilson，实际 `kappa={0.1200,0.1300,0.1340,0.1380}`，并未包含当前 frozen `kappa=0.14`；公开页面也没有逐配置 gauge/correlator bytes、config/trajectory IDs 或 checksums。该文献补强的是几何/纯规范 action 的 metadata 线索，不能提供本任务的 candidate-blind PP-even/A4P-odd E-reference、anchor `C2...C6`、独立 anchor chain、overlap `eta` 或 `C/R` bridge。

文字诊断：`公开元数据 lead -> 16^4/quenched/beta=6.0 命中 -> valence kappa/action protocol 不符且 raw bytes/IDs/hashes 未找到 -> S16T16 kappa=0.14 source gate=1/0/0/1 -> 不读、不代填、ABSTAIN`。它更新已列 literature leads 的元数据范围，不改变物理分母 `0/0/0/0` 或 Pion `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 跨任务来源排除：OSU-Q60a 的 Nt32 不能代替 S16T16

本轮在 Wilson F-lane 追到的 `OSU-Q60a` 只是可供继续找 Wilson loop 的 `N_t=32` 历史 gauge-source 线索：[Chiu & Hsieh](https://arxiv.org/abs/hep-lat/0305016) 给出 Wilson gauge、`β=6.0`、`16^3×32`，其后续 valence 计算使用精确手征 overlap/domain-wall 系列，而不是本任务固定的 Wilson valence `κ=0.14`。生产组原论文 [Kilcup et al.](https://arxiv.org/abs/hep-lat/9609006) Table 2 另列 `β=6.00,16^3×32,N_config=221` 的 quenched 条目，分析的是 staggered valence `m_q=0.01..0.04`；它未给 OSU-Q60a archive label、per-config IDs 或 gauge action，所以与 archive 的字节关系仍未知。

这不能替换本任务 [固定数据合同](../../doc/pion_projection.md)：Pion 明确要求原始 `S16T16` gauge 几何 `16^3×16`、quenched Wilson gauge、Wilson valence `κ=0.14`、给定 `wilson_b6.0`…`wilson_b6.49` 配置序列、局域源和反周期时间边界的 fermion solves。OSU 的 `N_t=32` 与目标 `N_t=16` 不同；论文中的 staggered/overlap valence summary 也没有任务需要的同快照 Wilson `PP-even/A4P-odd` configuration-level correlators、独立 anchor chain、trajectory IDs、checksums 或 dependence/TV receipts。即使今后取得 OSU raw gauge bytes，也只能另立几何/valence 变更后的探索性研究，不能混入当前 anchor/E-reference 或扩大当前 Pion 物理分母。

文本诊断：

```text
Pion frozen contract -> 16^3x16 / Wilson valence kappa=0.14 / named S16T16 files
  -> OSU-Q60a metadata -> 16^3x32 / beta=6 / quenched gauge candidate
  -> Nt mismatch + no task-matched Wilson PP/A4P snapshot or anchor receipts
  -> no cross-task substitution; physical denominator remains 0/0/0/0
  -> NOT_READY/UNCERTIFIED, physical_score=null, sealed inputs closed
```

因此其他 agent 只把 OSU-Q60a 留在 Wilson F 的来源追踪表；Pion 继续沿原有 `S16T16` immutable source、独立 candidate-blind E-reference、anchor 支持/覆盖与 `C/R` bridge 门推进，不从 F-lane 的候选数或论文结果导入任何 Pion 观测量。

### 2026-12-01 跨任务来源排除：Bali–Schilling 16⁴ 静态势不是 Pion anchor/E-reference

[Bali & Schilling, Phys. Rev. D 46, 2636 (1992)](https://doi.org/10.1103/PhysRevD.46.2636) 的 β=6、16⁴ 纯规范 Wilson 研究公布的是 Wilson-loop 静态势与 overlap 汇总；其表 IV 可用于 Wilson F 的文献量级对照，但未做本任务要求的 Wilson valence `κ=0.14` pion solves，也没有 configuration-level `PP-even/A4P-odd` correlator arrays、candidate-blind E-chain、anchor `C2…C6`、配置 IDs/checksums 或依赖/TV receipts。几何和 gauge-action metadata 相符不等于 valence observable 或数据快照相同；该论文的 `aV(R)` 也不能换算成 pion ground-mass reference。

文字流程：`pure-gauge 16^4 beta6 Wilson loops -> static V(2),V(3) summary -> no valence kappa / PP-A4P / anchor features -> exclude from Pion score and E-reference -> physical denominator stays 0/0/0/0, NOT_READY/UNCERTIFIED`。不下载配置、不增加物理分母、不修改 anchor 或目标合同；Pion 继续 `physical_score=null`、sealed inputs closed。

### 2026-12-01 IUT target-specific support 的最佳情形止损界

新增独立 CPU 方法候选 [`bounded_block_risk_iut_support_bound.py`](bounded_block_risk_iut_support_bound.py) 与[图文筛查](bounded_block_risk_iut_support_bound_20261201_v1/README.md)，不改变当前 IUT reducer、默认 `N=4000` 或已冻结的 score contract。对 `D=[L,U]`、`U-L<=R`，令 `t=(m-L)/(U-L)`。实际 unclipped contrast 为 `s(m)=((m-r)^2-(m-c)^2)/R^2`；因 `r,c∈D`，固定 `m` 时有 `|s(m)|<=M(t)=max(t²,(1-t)²)`。失败计划块仍记 `−1`，若失败比例为 `f`，则经验均值的最乐观上界为 `(1−f)M−f`。把整体计划支持 `[-1,M]` 仿射映到 `[-1,1]`，会把现有 Eq. (3.26) Markov 半径和有限计划 TV 均值罚项一起乘 `lambda=(1+M)/2`；anchor/common-bias shift 继续按原 score 单位扣除。因此 `mean_ceiling−lambda*(radius+2TV)−C` 是 target-specific candidate 的**最佳情形 LCB 上界**：若它 `<=.05`，在该固定目标点任何 observed path 都不可能放行；若 `>.05` 仅表示没有被此支持界排除，绝非充分功效或覆盖条件。

当前默认 `R=2.9,D=[.1,3]` 的中点质量 `m=1.55` 有 `t=.5,M=.25,lambda=.625`。沿用 `N=4000, gamma_ps=.20, alpha_score=.04, TV=.001`，现有 Eq. (3.26) 半径 `0.3200230947`，`radius+2TV=0.3220230947`。假设没有失败、没有 `C`，且每块都达到该点理论最大分数 `.25`，旧 support-only route 的 LCB ceiling 仍为 `−.0720231`，support-adaptive 候选为 `0.0487356<.05`。因此，只要目标集合 `A*` 包含 `1.55`，该新路线在 `N=4000` 下也被中点止损界排除；在同样理想前提下首次严格超过 `.05` 的必要计划量为 `N=4036`，旧路线为 `7997`。4036 只避免理论上不可能，裕度仅约 `2.5e−5`，不应直接作为生产预算。失败块或正 `C` 会进一步压低 ceiling；exact values、失败/偏差 sensitivity 和目标位置曲线见 CSV/图。

定向 `tests/test_pion_iut_support_bound.py` **4 passed**；`py_compile`、`git diff --check` 通过，source hashes **4/4**、artifact hashes **7/7** 匹配。图左比较旧/新 ceiling 随 `t` 的变化，图右标出中点处 `N=4000/4035/4036/7997` 的严格门线；报告完全解析生成，没有 Monte Carlo samples，物理 score planned/valid/failed/abstained=`0/0/0/0`。它没有实现 target-dependent score schedule、没有接 evidence adapter，也没有认证真实 gap/TV、anchor coverage、target/reference bridge 或共同偏差 `C`。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一 Pion 实施项：**若要把此数学候选接入 IUT，新增显式 opt-in route，按每个端点 `M(t)` 仿射重标分数、随之缩放 radius/TV，并在 receipts 中绑定 target-dependent schedule/source map；证明实际 endpoint LCB 是“仿射经验均值减去凸 `lambda(t)` 项”，故为凹函数、随机 `A*` 的最小值仍取端点。保留当前固定半径 route 和六端点全域区间 route；增加 `t=0,.5,1`、失败比例、非零 `C`、目标集含/不含中点、端点/稠密网格对照与 hash/denominator 图文诊断。只有独立 reviewer 核准新 score map 与目标集覆盖后才可写入 evidence adapter；不得把 `N=4036` 的必要条件说成实际功效、coverage 或物理 pass。

### 2026-12-01 target-adaptive support IUT 的 opt-in CPU reducer

按上一项把候选实现为独立 [`bounded_block_risk_iut_adaptive_support.py`](bounded_block_risk_iut_adaptive_support.py)，原 [`bounded_block_risk_iut.py`](bounded_block_risk_iut.py) fixed-support 默认、全域 endpoint route 和 evidence adapter 均未改动。调用者必须另给 `adaptive_score_map_receipt_sha256`；它只做 SHA-256 语法检查，不认证 receipt bytes。对 `t=(m-L)/(U-L)`、`M=max(t²,(1−t)²)`，valid score 满足 `[-M,M]`，planned failure 仍为 `−1`。令 `lambda=(1+M)/2`、`z=(s+(1−M)/2)/lambda`，则完整计划支持 `[-1,M]` 映入 `[-1,1]`。把 Eq. (3.26) 的 `z`-LCB 逆变换回原 score 单位后，得到

```text
L_s(t) = mean_planned[s(t)] - lambda(t) * (radius + 2*TV) - anchor_shift
```

`anchor_shift` 保持原 score 单位，不随 `lambda` 缩小。固定比较的计划均值对 `t` 仿射，`lambda(t)` 是凸函数，`radius+2TV >= 0`，因此 `L_s(t)` 凹；对整个 target interval 的决策只需端点最小值。这个论证给随机 `A*` 的 IUT joint pass/abstain 逻辑提供点位子集关系，但不会给整域同时置信带。

图文包 [`bounded_block_risk_iut_adaptive_support_20261201_v1/README.md`](bounded_block_risk_iut_adaptive_support_20261201_v1/README.md) 用 `N=4000` 的极理想饱和支持路径作 target-grid：三项全部设置 `candidate=1.55, reference=3.0`，在中点 `M=.25, lambda=.625`，valid 每块都达到 `.25`。即便如此，中点 adaptive LCB 仍为 `0.0487355658<.05`；fixed-support 为 `−0.0720231`。40/4000 个失败块记 `−1` 后，adaptive 中点降至 `0.0362356`。在 target interval `[1.35,1.75]` 上端点最小 adaptive LCB 为 `−0.0321000`；旧路线为 `−0.1409886`，两者都 abstain。图中全域 curve 是 pointwise 描述，interval decision 仍只由端点规则给出，不冒充 simultaneous band。

定向 `tests/test_pion_iut_adaptive_support.py` **5 passed**：核验 score affine map、失败块进入 planned 分母、映回的 radius/TV 与 anchor 单位、部分越界目标集弃权、无 valid block 弃权，并以 31 个 interval 内点逐一验证曲线在 endpoint chord 上方、最小值不低于端点最小值。诊断生成的 source hashes **5/5**、artifact hashes **5/5** 经测试匹配；图、`target_profile.csv`、协议和分母说明均在版本化目录。该实现只是数学/数值原型，不是 coverage calibration、功效证明或生产路由；支持界已表明固定 `N=4000` 的中点即使最理想也不够，故目前不应接入物理 evidence adapter。

下一步 CPU 工作：在事前冻结的 synthetic null grid 中，以固定真实 `m*` 分别构造“单一 comparator 恰为 `.05` null”“多个 null”“m* 靠近 strict gate”，并对含真值/越界的随机 `A*` 比较 target-adaptive 与 fixed-support 的 false-release rate、功效和弃权分母；同时复核 score-map schedule receipt 的 source/config/block-ID binding。现有 alpha 账仍应为 pointwise `.04` 加 target-set miss `.01`，不得因三个 comparator 或端点而随意改乘数；没有独立标定前只能写 conditional prototype。若模拟支持有效性，再由实际来源、anchor/reference bridge、gamma/TV 与 common-bias receipts 决定是否另立生产 adapter；缺任何项继续 `ABSTAIN`，Pion=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 target-adaptive IUT 的 IID null/power 校准屏幕

按上一项新增 [`iut_adaptive_support_calibration_diagnostic.py`](iut_adaptive_support_calibration_diagnostic.py) 与[双 panel 图文包](bounded_block_risk_iut_adaptive_support_calibration_20261201_v1/README.md)。每个 replicate 有 `N=10,000` 个 IID bounded block；真值固定 `m*=1.55`，每块在 `+0.25/-0.25` 之间取值，使指定的 null 均值恰为 `.05`。alpha 账为 pointwise `.04`、anchor miss `.01`、总 `.05`；10000 replicates/情景，seed `20261201137`，并以 Wilson 95% 区间量化模拟误差。情景覆盖单一 null、三项 null、完全依赖 score path 但仍 100% 包含真值的随机 `A*`、设计 miss `.009` 的 undercoverage 负控，以及均值 `.09/.12` 的 alternatives。

三个覆盖真值的 null 情景中，fixed 和 adaptive 均为 `0/10000` joint false release，Wilson 上界 `.000384`。当 `A*` 依赖第一条 score block、但构造上总含固定 `m*` 时，经验 coverage 为 `10000/10000`，joint false release 仍 `0/10000`。故意以 `.009` 概率把 `A*` 移到 `[.1,.2]` 的负控中，实际 coverage `9917/10000=.9917`，两条路线均 false-release `83/10000=.0083`（95% Wilson `.00670–.01028`）；这展示 target-set miss 单独耗用 anchor alpha，不能拿已观测的 endpoint LCB 替代覆盖门。

在固定 midpoint、均值 `.09` 的窄 alternative 上，adaptive joint power `1032/10000=.1032`、fixed 为 `0/10000`；均值 `.12` 时分别为 `1.0000` 与 `.9852`。这表明该特定 IID 两点分布下支持缩放减少半径，并有有限的 near-gate 功效收益；不是一般 power guarantee。图左展示覆盖情景的 false-release rate/置信区间与 `.04/.05` 线，图右展示两种 alternative power。模拟使用 `gamma_ps=1` 的 IID 假设，不包含 Markov 自相关、非平稳初态、实际 gap/TV、score learning/adaptation、anchor `C/R` 或候选盲 reference。

`tests/test_pion_iut_adaptive_support_calibration.py` **1 passed**；加入 reducer、profile 和 calibration 后相关 PR #5 定向测试 **10 passed**（adaptive reducer 5、IID screen 1、support bound 4），`py_compile`、source hashes **4/4**、artifact hashes **5/5**、`git diff --check` 均通过。每 replicate 的 blocks P/V/F/A=`10000/10000/0/0`；真实物理证据 denominator 仍 `1/0/0/1`。route 仍未接 evidence adapter；下一步不是重复 IID grid，而是用已冻结 score schedule 构造依赖 Markov toy、验证 gap/TV receipt 如何进入 family-one pointwise alpha 与有限计划 mean correction，再对 source/config/block IDs 做 schema binding。除非实际 anchor、target coverage、E-reference 与 common-bias receipts 逐一闭合，不得升级；Pion=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 target-adaptive IUT 的两态 Markov null/power 与 receipt-binding 屏幕

按上述下一项新增 [`iut_adaptive_support_markov_calibration_diagnostic.py`](iut_adaptive_support_markov_calibration_diagnostic.py) 和[三联图文报告](bounded_block_risk_iut_adaptive_support_markov_calibration_20261201_v1/README.md)。该 synthetic route 用二态 reversible chain；转移矩阵以 `P(1|1)=p+(1-p)rho`、`P(1|0)=p(1-rho)` 构造，score 为 `±0.25`，所以 stationary mean 精确可设为 `.05` null 或 `.09` alternative。`rho=.5` 时 `gamma_ps=1-rho²=.75`；`rho=0` 是 `gamma_ps=1` 控制。非平稳格从初始 TV `.02` 经 `B=2` 次 burn-in 收缩到 scored-path TV `.005`，因此 family-one stationary alpha 为 `.04-.005=.035`，再扣 finite-plan mean shift `2*TV` 和未缩放 anchor/common-bias `C=.002`。另加一个 0.9% target-set miss 负控，完整覆盖情景中的 `A*` 由首个 block 决定、但构造上仍包含固定 `m*=1.55`。

![两态 Markov 条件下的 false release、power 与误差罚项](bounded_block_risk_iut_adaptive_support_markov_calibration_20261201_v1/markov_null_power_and_penalties.png)

设定为每格 `N=20,000` planned blocks、2,500 个 Monte Carlo replicate、seed `20261202137`。`gamma_ps=.75, TV=.005` 的单 null 与三 null 覆盖格，两条 route 都是 `0/2500` false release，Wilson 95% 上界 `.001534`；这只是有限模拟误差描述，不能证明 `.04` 控制。故意 miss 的格中 `A*` coverage=`2475/2500=.990`，两条 route 各在 `25/2500=.010` replicate 放行，恰好与这次 seed 的 miss 数相同；它展示了 conditional score IUT 不会替 target-set coverage receipt 兜底。近阈值 alternative `.09` 下，`gamma_ps=.75, TV=.005` 的 adaptive power 为 `114/2500=.0456`（Wilson `.03810–.05450`），fixed-support 为 `0/2500`；`gamma_ps=1, TV=0` 控制中 adaptive 为 `2500/2500`，fixed-support 为 `0/2500`。差异只适用于本两点链和固定分数映射，不是普遍功效结论。

在中点 `t=.5`，`M=.25, lambda=.625`。Markov `.75` 格的 unit-support radius 为 `.052158`，映回 adaptive raw-score radius `.032599`，TV raw 均值罚 `.00625`，再加 `C=.002`，总罚 `.040849`；fixed-support 对应总罚 `.064158`。这次链的 exact synthetic post-burn-in 初律偏差在 `m*` 映射后的有限计划 raw-score 均值位移仅约 `2.5e-7`，而 theorem 采用的保守上界仍为 `.00625`；报告与 CSV 并列 exact contraction 和上界，避免把小 toy 偏差当作 receipt。

[`binding_manifest.json`](bounded_block_risk_iut_adaptive_support_markov_calibration_20261201_v1/binding_manifest.json) 展示 canonical digest 将诊断 source SHA、synthetic scenario/config IDs、有序 planned block-ID hash、seed 与完整 score-map schedule hash 绑定；测试把 block-ID hash 改动后确认 receipt digest 随之改变。这验证的是 schema 的输入敏感性，receipt hash 仍不认证外部 bytes，也没有 production source/config identity。三联图分别显示 false-release 和 power 的 Wilson 区间、以及 Markov/TV/anchor penalty 拆分；完整 denominator 是每情景 replicate `2500/2500/0/0`、每 replicate 的 block `20000/20000/0/0`、三 comparison `3/3/0/0`，物理分数 denominator `0/0/0/0`。

`tests/test_pion_iut_adaptive_support_markov_calibration.py` **3 passed**；PR #5 全套 CPU tests **389 passed in 5.59 s**；`py_compile`、`git diff --check` 通过，source hashes **4/4** 与 artifact hashes **7/7** 匹配。该屏幕补齐的是 gap/TV 公式进 LCB、有限计划 TV mean correction、score-map/source/config/block ID 绑定的 synthetic schema 演示；未验证真实 block chain 的 `gamma_ps`、burn-in TV、anchor 覆盖、common-bias `C`、E-reference bridge 或 production score map，也未接 evidence adapter。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。下一边界是给真实来源 reader 定义可审阅的 immutable receipt payload 与负控（source bytes/config IDs/block IDs/schedule/failed denominator 任一错绑即弃权），并对 Markov 初始 TV 的正负最不利偏移和独立非平稳 stress 做覆盖屏查；在独立校准与 review 完成前保持 opt-in prototype。

### 2026-12-01 Pion Markov 初始 TV 的正负号敏感度屏幕

为核对前一节的 TV 处理没有暗中依赖偏移方向，新增 [`iut_adaptive_support_initial_tv_sign_diagnostic.py`](iut_adaptive_support_initial_tv_sign_diagnostic.py) 与[三联图文包](bounded_block_risk_iut_initial_tv_sign_20261201_v1/README.md)。在同一 reversible 两态链 `rho=.5, gamma_ps=.75`、同一 stationary null 均值 `.05`、`N=20,000` 和 2,500 replicate 下，分别从 `p+TV` 与 `p−TV` 的 scored-start 分布开始，之后使用完全相同的转移核；目标集端点仍由首块依赖选择且每次都覆盖 `m*=1.55`。

两种符号均使用 `alpha_stationary=.04−.005=.035`、中点 `lambda=.625`、adaptive raw mean 罚 `2 lambda TV=.00625`、fixed-support 罚 `.01`，anchor/common-bias `C=.002` 不随映射变化。toy 的 exact finite-plan null mean 位移分别为 `+2.5e−7` 与 `−2.5e−7`；保守 `.00625` 罚比两者绝对值大 25,000 倍。经验 null 均值分别为 `.04999247±.00005989` 与 `.05000454±.00005990`（±1.96 MCSE），都覆盖各自解析期望 `.05000025/.04999975`。两侧 adaptive 与 fixed-support 都是 `0/2500` false release，Wilson 上界 `.001534`；这仍只是小型有限 toy screen，不能证明 theorem 的实际 coverage。

![初始 TV 正负偏移与共同保守罚项](bounded_block_risk_iut_initial_tv_sign_20261201_v1/initial_tv_sign_stress.png)

文字流：`固定 stationary score null -> 初律取 ±TV -> 同一 rho=.5 转移核收缩 -> exact finite-plan mean shift 符号翻转 -> stationary alpha 与 2 lambda TV 罚项保持不变 -> 两侧 null false-release 屏查`。报告 Pion/route 分母为每 sign `2500/2500/0/0` replicate、每 replicate `20000/20000/0/0` block、三比较 `3/3/0/0`，目标集覆盖 `100%`；真实物理分数 denominator 仍 `0/0/0/0`。

`tests/test_pion_iut_adaptive_support_initial_tv_sign.py` **2 passed**；PR #5 全套 CPU tests **391 passed in 6.07 s**；`py_compile`、`git diff --check` 通过，source hashes **4/4** 与 artifact hashes **5/5** 匹配。正负符号回归只核对该两态模型中 reducer 的 absolute-TV 算术，不覆盖非平稳或自适应 score maps、真实 gap/TV receipt、anchor 依赖、reference bridge、common-bias `C`，也未接 evidence adapter。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。下一步仍是对真实来源 reader 的 immutable receipt payload 做字段错绑弃权测试，并接入独立核验的 block identity、schedule、初始 law、目标集覆盖、anchor/reference bridge 和 `C/R` receipts；没有这些输入，不将该 CPU 屏幕升级为物理证据。

### 2026-12-01 target-adaptive IUT 的 immutable-binding reader wrapper

新增 [`iut_adaptive_support_receipt.py`](iut_adaptive_support_receipt.py)：receipt schema 将 `SourceByteSnapshot` 中每个已捕获文件的 SHA-256/字节数、有序 configuration IDs、有序 planned block IDs、reference/candidate 数组 dtype/shape/内容 hash、valid-mask hash、planned/valid/failed/abstained 分母、完整 target-dependent score schedule 及其 hash、整套 decision contract 一起绑定。wrapper 先按运行时 snapshot/数组/IDs/schedule/decision contract 重建 payload，再核验 payload digest 和逐字段相等；任一错配返回 `ABSTAIN_ADAPTIVE_RECEIPT_BINDING` 且 comparisons 为空，匹配后才调用 opt-in reducer。

该 reducer 将所有 `valid_blocks=False` 的计划块作为 `−1` failure，因此本 schema 强制 `abstained=0` 并由 `planned−valid` 重建 `failed`；如果来源 reader 对某些 planned IDs 没有可评分结果，调用方需在这个 reducer 之外保留其 abstention，不能静默改记 failure 或 drop ID。receipt 诊断流为：`capture immutable source bytes -> reader yields exact arrays + ordered IDs + valid mask -> bind score schedule + all decision evidence hashes + closed denominator -> recompute at call site -> all match: call adaptive IUT / any mismatch: abstain`。

[`test_pion_iut_adaptive_support_receipt.py`](../../tests/test_pion_iut_adaptive_support_receipt.py) **12 passed**：覆盖 JSON 落盘再读、有效但有 1 个 planned failure 的 `64/63/1/0` 分母，以及 source-byte snapshot、配置/区块顺序、数组、mask、schedule、决策字段、失败分母和 digest 的字段错绑负控；这些负控均弃权。另 `py_compile` 与 `git diff --check` 通过。所有 receipt bytes 和 scores 均为临时 synthetic fixture。

**证据边界：**这是绑定一致性 preflight，不是 source parser，也不证明 arrays 实际从该 snapshot 派生；真正的 reader 必须只消费所绑定的 `SourceByteSnapshot`，并将 reader/scorer/reducer 精确源码 bytes 一并纳入快照，独立核验者还须审计该数据流。哈希本身不认证签发者或 scientific claim。此 wrapper 仍未进入 Pion `evidence_adapter` 的 production statistical gate，也未生成真实 block/anchor/reference/`C/R` receipt。当前 `tasks/pion_projection`/`results/pion_projection` 的文件盘点只找到 synthetic 输入与 coverage/Monte-Carlo `.npz`，没有此任务可用的 raw gauge、propagator 或 configuration-level correlator package；搜索范围和扩展名有限，不能推断外部没有数据。Pion 继续 `NOT_READY/UNCERTIFIED`、物理 denominator `0/0/0/0`、`physical_score=null`、sealed inputs closed。

**下一步：**接入 source-specific immutable reader 前，先冻结其 snapshot 文件角色映射及 parser/scorer 源码集合；在 reader 内用同一 captured bytes 导出 arrays 和 IDs，再调用本 wrapper，并保留所有 failed/abstained planned IDs。随后增加 reader-to-wrapper 集成负控（文件 hash、parser bytes、数组顺序、score-map、failed mask 分别改动），最后再考虑把 adaptive decision 作为 opt-in 送入 evidence adapter。若任何一个 source、reader hash 或 target/anchor/reference/`C/R` receipt 缺失，就返回 abstain，不升级物理状态。

### 2026-12-01 synthetic snapshot-reader → IUT wrapper 集成屏幕

新增 [`test_pion_iut_snapshot_reader_integration.py`](../../tests/test_pion_iut_snapshot_reader_integration.py)，只作为 reader 数据流合成夹具，不假设生产数据格式。测试把 fixture JSON 与 parser 源码都纳入 `SourceByteSnapshot`；执行的是快照中的 parser bytes，parser 再从同一 snapshot 读 score bytes、导出 arrays/config IDs/ordered block IDs/valid mask/schedule/decision contract，最后将这些对象和同一个 snapshot 交给 receipt builder 与 adaptive IUT wrapper。

负控在 capture 后改写磁盘上的 JSON 与 parser 文件；reader 仍读到捕获的原始 bytes，receipt 记录两个 source file 的 SHA-256 与 byte count。输入有 64 个 planned block，其中一个 `valid=false`，因此 block denominator=`64/63/1/0`；对 receipt 使用反序 block IDs 会得到 `ABSTAIN_ADAPTIVE_RECEIPT_BINDING` 且 comparisons 为空。文本诊断流：

```text
explicit source-role map + expected SHA -> capture input and parser bytes once
  -> execute captured fixture parser -> derive arrays and ordered IDs from captured input
  -> bind arrays/mask/schedule/decision and full denominator -> wrapper recomputes bindings
  -> exact match: opt-in reducer; any changed order: ABSTAIN with no comparisons
```

`python -m pytest -q tests/test_pion_iut_adaptive_support_receipt.py tests/test_pion_iut_snapshot_reader_integration.py` **13 passed**。该夹具验证“同一批被捕获 bytes 被 reader 消费并被 wrapper 绑定”的软件路径；其 `reader_derivation_authenticated=false` 字段仍为 false，因为 hash/自包含测试不能认证文件来源、生产 parser 的审阅状态或科学解释。production Pion source package 当前仍未找到，真实文件角色映射、parser/scorer closure、anchor/reference/`C/R` receipts 与 evidence-adapter 接入都未完成；该屏幕没有增加任何物理 denominator，仍 `0/0/0/0`、`physical_score=null`、`NOT_READY/UNCERTIFIED`、sealed inputs closed。

**下一步：**不再对同一 JSON fixture 扩网格。若出现获准且带 manifest/checksum 的原始 source package，为真实格式冻结文件角色表与 reader/scorer 精确源码集合，再让 production reader 只从对应 snapshot 导出 block data；覆盖缺文件、多余/重排 config 与 block ID、解析失败、无效 mask 和 partial abstention 的闭合 denominator 负控。只有依赖、anchor target coverage、E-reference bridge、common-bias `C/R` 都有独立 receipts 后，才考虑接入 evidence adapter；缺项继续 abstain。

### 2026-12-01 在已知正谱 alias 上检验额外三阶矩（合成 CPU）

上一节已证明 `C_fold(2,3,5,6)/C_fold(4)` 的四特征可被 ground mass 相差 `0.30` 的两组正周期谱近乎完全 alias。本轮没有扩大同一谱网格，而是从正谱解析式提出一个新的 **development-only** 特征：令 `X=cosh(E)`、以 `t=4` 正权重归一化，使用

```text
m1 = (C3+C5)/(2 C4) = E[X]
m2 = (C2+2 C4+C6)/(4 C4) = E[X²]
h3 = (C1+C7)/(2 C4) = E[cosh(3E)]
m3 = (h3+3 m1)/4 = E[X³]
```

对 ground node `x0=cosh(m_ground)`，有 `X≥x0`，故任意固定 `z=(a,b)` 满足 `E[(X−x0)(a+bX)²]≥0`。于是 `x0≤zᵀM1z/(zᵀM0z)`，其中 `M0=[[1,m1],[m1,m2]]`、`M1=[[m1,m2],[m2,m3]]`；精确矩阵时最小广义特征值给出该 2 阶多项式族的上界，最后以 `acosh` 转质量。它可收紧质量**上界**，并为 alias 检查提供新 feature；不会自动提供正的质量下界或有限样本覆盖。

新增 [`anchor_third_moment_alias_diagnostic.py`](anchor_third_moment_alias_diagnostic.py) 与[图文报告](anchor_third_moment_alias_20261201_v1/README.md)，直接从既有冻结 alias 的正权重重算 moments：两谱的 `m1/m2` 仍分别只差浮点数值量级，而 `m3` 差 `0.00393127`、`h3` 差 `0.01572508`。若对两个模型各自的 normalized `m3` 只作确定性 `±ε` 包络，这一对区间在 `ε<0.00196563` 时不重叠；该门槛是 toy 间隔的一半，绝不是测量误差或置信区间。普通 float64 广义特征值诊断映射到质量值约 `0.6576` 与 `0.6900`，远高于真值 `0.15` 与 `0.45`；没有 outward error enclosure，不能称作数值认证的上界，说明该矩阵路线在 toy 上即使按诊断值也很松。图左给出可区分窗口随 `ε` 收缩至零的过程，图右同时显示第三矩分离与松的特征值诊断值。

![额外三阶矩对已知 alias 的灵敏度与 float64 质量诊断值](anchor_third_moment_alias_20261201_v1/third_moment_alias_sensitivity.png)

定向 `tests/test_pion_anchor_third_moment_alias.py` **2 passed**；报告保存输入 alias 生成器、公式、完整 `m1/m2/m3/h3`、P/V/F/A、图与 source/artifact SHA-256。文字流程：`candidate-blind same-ensemble C1…C7 -> folded-PP periodic convention -> joint C1..C7 mean box -> (m1,m2,m3) -> Hausdorff/Rayleigh upper + direct alias-separation check -> identified set; any missing coverage/bridge -> ABSTAIN`。

**研究判断与限制：**这个新 feature 能把本项目已构造的那一对 alias 分开，只在共同 mean box 足够窄、且正谱/周期 convention 成立时；不能证明它对任意态数和 overlap 分布可识别。`C1` 对高激发态、热项和 source/contact 系统误差敏感；`m3` 放大尾部，必须预先预算这些误差，且需同一 candidate-blind anchor split 的联合覆盖。不允许根据 confirmation 数据挑选 `C1/C7` 或阈值。新增的是可审的下一候选，不是 production reader/score 变更。真实 block dependence、ground-weight/尾界、anchor→独立 E-reference bridge、common-bias `C/R` 及授权仍缺，physical denominator=`0/0/0/0`、`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**后续边界：**若将来获准的开发 bytes 到位，先让独立 reviewer 复核 `C_fold(1,7)` 约定、moment 代数与高阶尾误差；再用独立 candidate-blind panel 对原四特征与加 `m3` 的部分识别集合做联合覆盖/宽度对照，并含近简并、弱 ground overlap、热污染和拟合失败场景。若联合误差盒使这对 alias 仍相交，或集合半径仍超过既定 `C/R` 预算，就停止这条 map，保持 score-set/abstain；不重复这份 deterministic toy 作为 calibration。

### 2026-12-01 对固定 Rayleigh 向量上界作有理数外包（合成 CPU）

为避免把 `float64 eigvalsh` 的近似最小特征值称作已认证上界，新增 v2 图文包 [`anchor_third_moment_alias_20261201_v2/README.md`](anchor_third_moment_alias_20261201_v2/README.md)。计算只把浮点 eigensolver 用作挑选固定向量 `z` 的 proposal；随后把存储的 binary64 masses、正权重和 `z` 各自按精确二进有理数解释，权重按其精确有理和归一化。对每个 `cosh(m_i)` 用 18 阶正 Taylor 部分和与几何余项上界形成有理区间；对 `m1,m2,m3` 和固定 `Q(z)=zᵀM1z/(zᵀM0z)` 全程用 Python `Fraction` 精确端点算术。将 `Q` 上端向上量化到 `10^-30`；再在 `10^-12` 质量网格上二分，仅当候选质量的 `cosh` 有理下端不小于 `Q` 上端时接受。于是 toy 的固定向量 mass ceilings 为 `0.657605082253` 和 `0.689992932141`。图右的三角形是这个固定 synthetic 输入解释下的有理证书上端，菱形是真实 toy ground mass；图左仍显示两条 `m3` 确定性包络只在每侧半宽 `<0.00196563` 时分离。

该证书的范围仅是“当前保存的 binary64 两谱参数当作精确 dyadic 数”的确定性 toy 上界；它没有覆盖 moment 的有限样本误差、热/接触污染、未知正谱族、anchor 依赖、目标桥或物理 source。浮点特征向量只用于寻找较紧的 `z`，其计算精度不会进入证明，因为转换后的固定 `z` 随后完全以有理数传播。专题测试覆盖真实 ground-cosh 上界被包含、候选 mass 端点的 `cosh` 下界通过、source/artifact hash 与图生成；这里的 P/V/F/A 仍为 synthetic `2/2/0/0` 与 physical `1/0/0/1`。该方法增加的是 toy 算术证书，不会改变 Pion `NOT_READY/UNCERTIFIED`、`physical_score=null` 或 sealed-data closed。

![第三矩 alias 与固定向量有理上界：图左是确定性分离阈值，图右三角形是仅适用于存储 toy 参数的认证质量上界](anchor_third_moment_alias_20261201_v2/third_moment_alias_sensitivity.png)

### 2026-12-01 三阶对称矩仍不足以识别 ground node（精确正谱反例）

新候选 `m3=E[X³]` 可区分前面保存的那一对四特征 alias，但这不足以证明前三阶对称矩普遍识别最低谱点。新增 [`third_moment_nonidentifiability_diagnostic.py`](third_moment_nonidentifiability_diagnostic.py) 与[精确矩反例图文](pion_three_moment_alias_20261201_v1/README.md)：取 `X=cosh(E)`，基谱节点 `3/2,7/4,2,9/4` 各重 `1/4`。第二谱在 `5/4` 加 `e=1/32`，旧节点权重按 `w_i'=1/4−e(4,−6,4,−1)_i` 调整为 `1/8,7/16,1/8,9/32`，全部严格为正且总和仍为 1。由于 `(4,−6,4,−1)` 是在四个旧节点上对 `q(5/4)` 的三次 Lagrange 插值系数，两谱 `m0,m1,m2,m3` 的 Fraction 值逐项完全相同；但最小节点从 `3/2` 变为 `5/4`，`E0=arccosh(X0)` 相差约 `0.2693`，大于当前 `2C=0.058` 的既定宽度预算。图左两谱矩点重合，图右地态能量不同。

专题 `tests/test_pion_three_moment_nonidentifiability.py` **2 passed**；PR #5 全套 CPU tests **408 passed in 8.43 s**，`py_compile`、source/artifact hashes 与 `git diff --check` 均通过。测试验证正权重、归一化、`m0…m3` 精确有理相等、报告哈希和图；此反例只否定“任意正谱前三阶矩足够识别”这一一般说法，不声称原始完整 folded-time 向量也 alias，也不否定固定有限态数/带 overlap floor 的子模型可能可识别。下一项可在既有 moment feasible set 中显式加入 ground overlap 下限 `η`，求排除此谱对所需的最小 `η`，并按冻结 `N=4000` 中点准入和 `C/R` 预算检验识别集宽度；但真实 `η` 必须由独立 anchor/source receipt 提供，不能从该 toy 拟合。

本反例 synthetic spectra P/V/F/A=`2/2/0/0`，physical anchor inputs=`1/0/0/1`；不读 sealed 数据。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。它更新的是“添加 m3 可恢复识别”的理论边界，并没有清除依赖、anchor 覆盖、E-reference、common-bias `C/R` 或授权门。

### 2026-12-01 overlap floor 对固定三阶矩 alias 的精确排除阈值

按上一节明确的 CPU 下一步，新增 [`ground_overlap_alias_threshold_diagnostic.py`](ground_overlap_alias_threshold_diagnostic.py) 与[三联图文包](ground_overlap_alias_threshold_20261201_v2/README.md)。诊断复用已保存的 exact positive-spectrum alias，而不是重新抽样：base 的最小 `X=cosh(E)` 节点为 `3/2`、归一化 `t=4` ground weight 为 `1/4`；alternative 的 ground node 为 `5/4`、weight 为 `1/32`；两者 `m0…m3` 完全相同。由于约束是 `w0>=eta`，当 `eta=1/32` 时 alternative 仍合法，只有 **`eta>1/32`** 才能排除这一个 witness；base 在 `eta<=1/4` 时仍合法。精确阈值两侧的 8 个情景均按 Fraction 判定，分母 planned/valid/failed/abstained=`8/8/0/0`。

图中两个 witness 的 ground energy 分别为 `0.962423650119` 与 `0.693147180560 a_t m_pi`，差 `0.269276469559`。按已选 `R=2.9, C/R<=0.01`，`C<=0.029`，允许的双侧宽度 `2C=0.058`；这一个 alias 已超预算 `4.643×`。因此 `eta<=1/32` 时，moment-only identified set 至少包含宽度 `0.269276` 的这对点；`eta>1/32` 时只能说该 alternative 被移除，其他正谱仍可能使整个 identified set 超宽，不能据此认证全局 `C/R`。

同图从现有 bounded-support Markov helper 读取冻结设置，在中点 `m=1.55` 计算与 overlap 独立的 score-chain 必要界：`N=4000` 的理想 best-case adaptive LCB ceiling=`0.04873556581<0.05`，因此在该假设组下无论观测分数如何都过不了严格门；首个超过门线的预算是 `N=4036`，ceiling=`0.05002524459`，只高出 `2.52e−5`，且假设零失败、零 anchor shift，不能当生产样本建议或功效保证。就算 `eta` 已排除 alias，也不会解除 `N=4000` 的独立 score-chain 门。

报告分母：eta 公式情景=`8/8/0/0`，中点 score-bound 调用=`2/2/0/0`，物理 anchor+score evidence=`1/0/0/1`；source hashes **6/6**、artifact hashes **11/11**，专题测试 **3 passed**、PR #5 全套 CPU tests **411 passed in 7.88 s**，图已目视检查。该工作只推进了“排除已知 witness 的最小 eta”并将其与预算线比较，不是完整正谱 moment feasible-set 证明，也没有 `eta`、谱覆盖、reference、gap/TV 或 `C` 的物理 receipt。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一位 agent 的明确任务：**构造带外向 moment boxes 的全正谱可行集合，在 `w0>=eta` 下对 ground node `x0` 做全局上下界优化；保留正权重约束，并用区间/有理数方式验证每个排除盒。先在已知 alias moment 上运行 `eta=1/32` 与略高于它的 floor：前者必须保留两谱并给出宽度下界，后者只需验证该特定反例退出，不能预设其余集合收缩。然后按 `2C=0.058` 判定全局直径是否仍超预算；输出图或逐盒文字账本、planned/valid/failed/abstained 分母与 unresolved 集合。并行单列 `N=4000` score-chain ceiling 已低于 `.05` 的止损结论；除非改变已冻结方法/预算并有明示研究决策，不要把 overlap floor 结果接成可 release 的物理 score。真实 eta 只能来自独立 anchor/source receipt，不能由这些 moment 数据估出来。

### 2026-12-01 三原子正谱反例：略高于 `1/32` 的 floor 仍不识别 ground mass

按上一节的全局 moment-cone 任务，新增 [`ground_overlap_moment_cone_diagnostic.py`](ground_overlap_moment_cone_diagnostic.py) 与[图文报告](ground_overlap_moment_cone_20261201_v1/README.md)。它复用 exact synthetic moments `m0…m3=(1,15/8,115/32,225/32)`，先从残余矩中扣除 ground atom `x0=101/100`、权重 `w0=83/1000`。残余归一化均值、方差和三阶中心矩为 `μ=1.9532933478735`、`v=0.01134269802554`、`κ=0.05543694045861`（各项在 JSON 中以 Fraction 保存）。令 `d=sqrt(κ²+4v³)`，构造两节点 `y±=μ+(κ±d)/(2v)`、正权重 `q−=(d+κ)/(2d)` 与 `q+=(d−κ)/(2d)`。此二点规则精确匹配残余的 0–3 阶矩；用整数平方根导出的 rational interval 包住两个节点与权重，并检验节点都在 `x0..7`、权重严格为正。因此加回 ground atom 得到一个三原子正谱，其 `m0…m3` 与 base 完全相等。所有节点也满足冻结质量支持 `[0.1,3.0]`：ground `E0=arccosh(1.01)=0.141303769486`，base ground `arccosh(1.5)=0.962423650119`。

这更新了 overlap-floor 的实质结论：在 `eta=17/512≈0.0332031` 时，旧 `x0=5/4,w0=1/32` alias 被排除，但新 witness 的 `w0=0.083` 和 base 的 `w0=0.25` 都仍合法。二者 ground-energy 差 `0.821119880634`，是 `2C=0.058` 预算的约 `14.16` 倍。`eta=0.083` 仍包含新 witness；`eta=0.084` 只排除这个具体 witness，不排除未知的其他谱。报告的 moment boxes 将 exact moment vector 作为中心；两组谱在中心处已经精确重合，所以任意包含中心的 outward box 都保留二者，误差半径不可能修复该 exact alias。图同时显示三组正谱的能量/权重和基态宽度对比。

`tests/test_pion_ground_overlap_moment_cone.py` **5 passed**，`py_compile` 通过，图已目视检查。分母：谱/floor 配对 `18/12/0/0`、物理 anchor/score evidence `1/0/0/1`；生成的报告含 source snapshot 与 artifact hashes。此处“精确”只指保存的有理数矩和按闭式 Gaussian quadrature 构造的 synthetic 谱，不是带有限样本的统计测量，也没有完整优化所有正谱可行集合。Pion 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；`N=4000` 的独立 score-chain ceiling `<0.05` 仍是单独的停止门。

**下一位 agent 的明确任务：**继续实现全局部分识别，不要再重复上述三点 witness。以真实冻结范围 `x∈[cosh(0.1),cosh(3.0)]`（或明确写出更保守的有理包络）和 `w0>=eta` 为约束，令 `r_j=m_j-w0*x0^j`，用三阶 Hausdorff 两个 `2×2` 局部化矩阵 `[[r1-x0*r0,r2-x0*r1],[r2-x0*r1,r3-x0*r2]]` 与 `[[U*r0-r1,U*r1-r2],[U*r1-r2,U*r2-r3]]` 的半正定条件检查残余测度是否存在。对 outward moment boxes 在 `(x0,w0)` 上做区间分枝/排除，保留无法判定盒并逐盒计数；通过节点/权重构造或独立 SDP 核验 feasible witnesses。至少覆盖 `eta=1/32,17/512,83/1000,84/1000`，输出 ground-mass identified-set 上下界/未决盒和与 `2C` 的比较。除非每个排除盒都可审计，否则结果标为外包/未认证而不能称全局界。物理 `eta`、anchor coverage、依赖与 E-reference/common-bias receipts 继续是独立缺口，不允许由 synthetic moment 集合推断。

### 2026-12-01 三阶矩锥的闭式全局解与四档 overlap-floor 压力例

上一节提出的“二维区间分枝”可对 exact point moments 进一步化简，新增 [`ground_overlap_moment_cone_global_diagnostic.py`](ground_overlap_moment_cone_global_diagnostic.py) 与[全局图文报告](ground_overlap_moment_cone_20261201_v2/README.md)。冻结质量支持 `[0.1,3.0]` 被有理区间包进 `x=cosh(E)∈[L,U]=[201/200,101/10]`；下端用 `cosh(0.1)>1+0.1²/2=L`，上端用到 `k=5` 的 cosh Taylor 部分和及 `9/182` 几何尾界证明 `cosh(3)<U`。

对 exact synthetic `m0…m3=(1,15/8,115/32,225/32)`，扣掉候选 ground atom `(a,w)` 后，三阶 Hausdorff 的下端矩阵

```text
A(a)=[[r1-a*r0, r2-a*r1], [r2-a*r1, r3-a*r2]]
```

不依赖 `w`；其 determinant 是 `5a²/64−75a/256+275/1024`。结合对角约束，ground node 精确上端为 `a_max=(15−√5)/8≈1.5954915`。上端局部化矩阵写成 rank-one downdate `B(a,w)=B0−w(U−a)(1,a)^T(1,a)`，其中 `B0` 正定；matrix determinant lemma 给出 `w≤w_max(a)=det(B0)/[(U−a)(B0_11−2aB0_12+a²B0_00)]`。全程使用 Fraction；导数正号由精确二次多项式在 `8/5` 的正值和负导数证明，故 `w_max` 在 `[L,a_max]` 单调增加。最低端 `w_max(L)=1689312500/19593229351≈0.0862192`，大于四档 `eta=1/32,17/512,83/1000,84/1000`。按三阶截断 Hausdorff 矩定理，两局部化矩阵 PSD 既必要又充分，因此每档 eta 的**保守有理支持 point-moment 可行集**均为全区间 `[L,a_max]`；这不是统计误差盒或物理质量区间估计。

为把 no-go 落到冻结的实际 `[0.1,3.0]` 支持内，对四个 eta 各构造一个 ground node `x0=1.01`、weight `w0=eta` 的正三原子谱；剩余两节点/权重由残余矩的 Gaussian 二点规则给出，并用 36 位十进有理 sqrt 包络验证严格正权重和支撑。四个 witness 都与 base 的 `m0…m3` 完全相同，ground energy 仍相差 `0.821119880634 a_t m_pi`，超过 `2C=0.058` 预算约 `14.16` 倍。因此 `eta` 提至 `0.084` 仍不能让三阶 moment score 满足当前全局 bias 宽度；有限半径 outward box 包住同一 exact center 时也保留这些谱对。报告图左显示四条 floor 低于 `w_max` 曲线，图右对比实际支持内的低 ground 与 base witness。

专题 `tests/test_pion_ground_overlap_moment_cone_global.py` **8 passed**，本轮 Pion worktree 全仓 CPU suite **424 passed in 8.57 s**，`py_compile`、`git diff --check` 通过，图已目视检查；报告含 exact source snapshots 与 artifact hashes。证据分母：四档 exact cone case `4/4/0/0`，物理 anchor/score evidence `1/0/0/1`。**本节替代上一节对 exact point moments 的区间 BnB 计划**；仍未解的是带非零统计 moment boxes 的全局端点优化/同时覆盖、真实 `eta` 与 anchor/source receipt、Markov/TV/独立性、E-reference bridge 及 common-bias `C/R`。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一步：**将已闭合的 point-moment cone 作为内核，对获准开发数据导出的联合 outward moment boxes 做区间分枝，记录每个排除/未决盒及真实 source/reader hash；若有限盒仍包含超过 `2C` 的正谱 witness，保留 abstain 并停止此 estimand 的校准。不要用 coarse rational point cone 宣称已求解非零测量误差下的物理 identified set，也不要从 synthetic `eta` 推出 anchor coverage。

### 2026-12-01 centered nonzero moment boxes 的 witness 保留屏幕

对上一节的第一个可判定分支新增 [`ground_overlap_moment_box_screen.py`](ground_overlap_moment_box_screen.py) 与[半径扫描图文报告](ground_overlap_moment_box_witness_20261201_v1/README.md)。已知正谱 base 与 `x0=101/100,w0=eta` 的低基态三原子谱在精确中心 `m0..m3=(1,15/8,115/32,225/32)` 完全同矩；所以任何**以该中心为中心的闭 outward moment box** 必然同时包含两者。对 `eta=1/32,17/512,83/1000,84/1000` 和相对半径 `0,10^-12,10^-8,10^-4,10^-2,1` 的 24 格屏幕，中心对所有盒内矩逐项成立，base 与低基态 witness 全部保留，分母 `24/24/0/0`。`m0=1` 固定，`m1..m3` 各用 `r·max(1,|m_j|)` 对称半宽；所有半径只是 sensitivity scenarios，不是实测误差或置信区间。

能量间隔使用不依赖浮点 `acosh` 相减的有理下界：正 Taylor 项加几何尾界给出 `cosh(0.9)<3/2`，因此 base ground energy `>0.9`；`cosh(0.15)` 的前三个正项已大于 `101/100`，因此低态 energy `<0.15`。二者 identified-set 直径严格 `>0.75 a_t m_pi`，超过当前 `2C=0.058 a_t m_pi` 预算。另以有理 Taylor 夹逼证明 `cosh(0.1)<101/100`、`cosh(3)>71/8>8`，显式复核全部谱节点落在冻结 `[0.1,3.0]` 支持内。图左按 eta/半径逐格标出 witness 保留；右图将严格 gap 下界与冻结 `2C` 横线对比。定向 `tests/test_pion_ground_overlap_moment_box_screen.py` **5 passed**；PR #5 全仓 CPU suite **429 passed in 8.12 s**；报告 source snapshot/artifact hashes 由测试逐项复核，`py_compile`、`git diff --check` 与图的目视检查均通过。

这**替代**在同一 synthetic center 上对每个盒子重复二维/多维 B&B：包含一个已知精确中心的盒不可能排除该中心的精确 alias，故无需用区间分枝来重新发现这一 lower bound。它没有求任意 off-center moment box 的全局端点，也没有真实 sampling coverage。下一步仅在获准的 immutable reader 提供**不包含该 synthetic center** 的生产联合 moment box 后，才对其实际 box 做 Hausdorff feasibility B&B，绑定 source/reader hash 并逐盒保留 unresolved；若生产盒含有任一宽度超过 `2C` 的正谱对，则停止该 estimand 校准并保留 score-set/abstain。独立 eta/anchor 覆盖、依赖、E-reference bridge 与 common-bias 收据仍未到位；Pion 状态维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-01 理论约束补全：独立来源与 TV 预算的组合规则

本节是理论输入复核，不改变已冻结的目标、分数或 alpha。已冻结合同仍为 `m*=a_t m_pi`、合同域 `[0.1,3.0]`、`R=2.9`、`delta_star=0.4205`、`C<=0.029`；这些是评分和精度设计，不是从 raw data 得到的目标质量、anchor 偏差或测量证据。

**依赖收据必须按真实来源路径计算。** 若以同一实际 Markov updater `P` 的 m-step 收缩 `||P^m-Pi||_2<=beta<1` 推导长度 `L` 的连续路径块，可用 `k=1+ceil((m-1)/L)` 得 `gamma_ps(block-chain)>=(1-beta^2)/k`；收据需绑定 `P/pi`、保存间隔、m、beta、L、配置顺序与 source hash。已有 D0–99 的 20 个长度 5 区块只是在图上定义的候选块，不能证明链平稳、非重叠区块独立或 `gamma_ps>=0.20`。score-chain 与 anchor-chain 各自需要独立身份及起始 law/burn-in/TV 收据。

**多个独立来源的初始 TV 要合并。** 若第 i 个独立流的 scored-path law 相对其声明的平稳路径 law 有 TV 误差 `epsilon_i`，则这些流的联合路径 law TV 至多 `1-product_i(1-epsilon_i) <= sum_i epsilon_i`。所以不能对 4000 个各付 `.001` 的独立起点只记一次 `.001`；必须证明各流已精确平稳、以一个联合初律给出单一 TV 事件，或按联合乘积界支付全部误差。单条同源路径上多个预注册 score function 共享同一个完整 scored-path TV 事件时，才可对此路径的 measurables 共用一次 TV 扣减；anchor/source 与 scoring path 的目标集合覆盖不能因此自动免付其独立误差。

**anchor / score 目标桥。** `m_eff(4)` 只是源上标量时，仍需证明逐配置/状态 anchor map 对同一个 `m*` 的支持和 bridge。当前 exact 三阶 moment 反例已在冻结 overlap-floor 压力范围内保留 ground-energy gap `>0.75`，大于 `2C=0.058`；因此在包含该合成中心的箱上继续缩半径或重复 B&B 不会识别目标。有效下一步是获准的 candidate-blind anchor source 导出联合 outward moment boxes，并与独立 E-reference/目标集合 `A*` 对接；若 `A*` 以至少 `.99` 的边际覆盖包住目标，可按现有 `.04 + .01` IUT 只做联合 pass/abstain，不输出逐点质量 CI。只要 `A*` 含 `m=1.55`，当前 `N=4000` 的最好情形 LCB ceiling `0.0487356<0.05`，所以该预算不能通过严格门；这是必要条件止损，不是建议把 `4036` 当生产预算。

诊断文字流：`每个 source/config/trajectory 与 block ID -> 分别导出 score/anchor 的 updater、平稳 law、burn-in 与 TV -> 对多个初律组合 TV -> source-bound anchor joint box 与 candidate-blind E-reference -> A* coverage / C-R gate -> score IUT -> 任一依赖/coverage/桥界未证即 ABSTAIN`。Paulin 的非可逆伪谱隙 Bernstein 结果明确以平稳链为前提，非平稳路径需另用该文 Proposition 3.15 的 TV 修正；不得把近似平稳误差隐去在 `gamma_ps` 内。[Paulin, arXiv:1212.2015v5](https://arxiv.org/html/1212.2015v5)

这些理论关系可冻结为后续 reader/reviewer 的验收规则，但没有补出真实 `gamma_ps`、各链 TV、`A*`、`eta`、E-reference 或 `C` 收据。物理 denominator 保持 `0/0/0/0`，Pion=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-01 Public Zenodo Nt=32 subset is not the required S16T16 input

补查到 [Zenodo record 17494830](https://zenodo.org/records/17494830)：公开 metadata 是 quenched Wilson plaquette `beta=6.0`、`16^3×32`，但标题/说明明确为 `ens_004_selected`、机器学习用途选出的子集，单个 archive 为 755 MB；页面没有给选中配置的 ordered trajectory/configuration IDs、Nt=16 counterpart、fermion solves、anchor/reference correlators 或 task-specific checksums。它与 Pion 固定数据合同的 `16^3×16`、Wilson valence `kappa=0.14`、局域源/反周期时间边界不匹配。

因此该记录只增加了一个可追踪的公开 Nt=32 lead，不产生 Pion raw-source receipt，也不能用于当前 Pion anchor/E-reference 或 score denominator。未完成 archive 下载、未解析 bytes；如后续另行作为几何变更的探索项目使用，须先核 MD5/文件清单和选择规则，再独立记录它与目标 ensemble 不可互换。文字流：`Zenodo selected Nt=32 metadata -> geometry/selection/valence 对不上 S16T16 contract -> 不代入 Pion reader -> source/anchor/E-reference gate 不变`。这项记录只说明已查的公开候选，不证明全球范围内没有别的开放 S16T16 数据。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 作者 convenience gauge files 字节检查：可作 reader 夹具，不是 Pion source

补充区分“完整 Zenodo archive 未下载”和“作者仓库里存在可公开下载的 convenience configurations”：LATTICE2025 pinned commit `032520642d25c3570300168ee6312823b8934550` 提供 `configs/16c32/Q0.pt`、`Q2.pt` 和 `Q8.pt`，本地 SHA-256 分别是 `de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`、`c3bc0ae666947032129bdb4a0904aab263584b3ba5b6a4731f5dbb219f6fc0bd`、`021f309df6fb14ed9a32bba95ad92a18c697a371aa883542ca9b6c7c8c992470`；Q4 convenience file 本轮未纳入。上游 README 列出这组按拓扑荷选择的 282/Q=0、472/Q=2、329/Q=4、591/Q=8。三份实际 tensor 都是 quenched gauge-only `16³×32, β=6.0` complex128 links，不包含本任务 `S16T16, κ=0.14` 的价夸克 PP/A4P 相关函数、anchor、独立 E-reference、Markov IDs 或目标 split。

安全容器检查未执行 pickle；轴约定来自上游 `spectrum.py` 和 `qcd_ml` hop 实现。三个文件的全量 Gram/determinant 数值屏、周期 plaquette 及 identity-kernel 单配置 `chi(2,5)` 开发图文见 Wilson PR #6 的公开来源诊断产物（路径 `tasks/wilson_loop/public_selected_config_audit_20261201_v1/README.md`，上游来源为 [作者仓库](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550) 与 [Zenodo record 17494830](https://zenodo.org/records/17494830)）。这些拓扑分层配置可以支撑其他任务的 parser 开发，但**不改变** Pion 的 source、anchor、目标质量或 score denominator，也不能拿 plaquette、identity Creutz 或 `Nt=32` gauge tensor合成 valence correlator。

数据流：`作者 pinned convenience files -> per-config byte/hash 与 shape/axis 诊断 -> topology-selected quenched Nt=32 gauge fields -> 不具备 S16T16 valence PP/A4P/anchor/reference -> 不接入 Pion score -> 保持 NOT_READY/UNCERTIFIED`。后续不应再把这一组已知不匹配文件重复当作 source 搜索候选；只有真正匹配冻结 ensemble、含 valence correlators 与 candidate-blind anchor/E-reference 的独立来源，才能启动 reader、依赖与 common-bias 校准。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 Optimize/Wilson 对同一批公开 Nt=32 gauge bytes 的后续诊断不构成 Pion evidence

PR #6 在同一 LATTICE2025 pinned Q0/Q2/Q8 convenience files 上补做了 exact stored-link residual scan 与 `rho=.10,n=5` spatial-stout / finite-T Creutz geometry diagnostic（当前有效图文报告位于 PR #6 的 `tasks/optimize_gaussian/d11_public_link_exact_residual_20261201_v1/` 与 `tasks/wilson_loop/spatial_stout_public_diagnostic_20261201_v2/`）。stout v1 曾因 spatial shift 轴偏移被独立路径参考发现并在 PR #6 标记作废；请只把 corrected v2 视为 CPU 几何开发记录。无论哪版，文件仍是 topology-selected quenched `16^3×32` **gauge-only** 单配置；不含 Pion 目标 `S16T16, κ=.14` valence PP/A4P、独立 anchor、candidate-blind E-reference、ordered Markov IDs 或目标 split。因此这些跨 task 结果不增加 Pion 的 source、anchor、score 或依赖分母，也不能将其它 task 的残差/Creutz 数字移植为 Pion 测量。

诊断文字流：`同一公开 Nt=32 gauge bytes -> Optimize exact-link / Wilson stout geometry development -> 缺少 Pion valence correlators 与独立目标桥 -> 不接入 Pion reader/IUT -> source 与物理分母保持未认证`。下一步仍只应寻找或由授权输入提供严格匹配的 `S16T16 κ=.14` PP/A4P source、独立 anchor/E-reference 及其 source/trajectory/block identity；拿到后再做 source-bound outward moment boxes、anchor bridge、依赖/TV 联合预算与 `C/R` 覆盖诊断。此前已证明的三阶 moment 正谱 alias 和 `N=4000` score-chain 必要界仍适用；若新真实 box 仍含宽度超 `2C` 的 witness，继续 abstain。当前 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed 不变。

### 2026-12-01 有限精度观测盒下的任意弱低能态可见性

为把“需要独立 overlap 下界”变成可直接检查的阈值，新增 [`anchor_finite_precision_overlap_diagnostic.py`](anchor_finite_precision_overlap_diagnostic.py) 和[解析敏感度图文包](anchor_finite_precision_overlap_20261201_v1/README.md)。使用冻结的 `T=16` folded-PP 约定

```text
C_fold(t) = Σ_n A_n cosh(E_n(8−t))
c_t = C_fold(t)/C_fold(4) = Σ_n p_n K_t(E_n)
K_t(E) = cosh(E(8−t))/cosh(4E),  p_n≥0, Σ_n p_n=1.
```

这里 `p_n` 是 `t=4` 归一化谱权重，与此前 overlap-floor moment 诊断的约定相同。若一个内部可行谱 `p_base` 的特征点位于逐坐标 outward box 内部，向其加入能量 `E_low`、权重 `ε` 的低态，`p_ε=(1−ε)p_base+εδ_E_low`，则 `c_ε(t)−c_base(t)=ε[K_t(E_low)−c_base(t)]`。若第 `t` 坐标尚有正 slack `s_t`，该低态仍在盒内的充分且可计算条件为

```text
ε ≤ min_{t:D_t>0} s_t / D_t,   D_t=|K_t(E_low)−c_base(t)|.
```

诊断扫描有效折叠时刻集合 `{3,4,5}`、anchor moments `{2,…,6}` 和 `{1,…,8}`，以及正盒半宽 `10^-5…10^-1`。在纯解析示例 `E_base=0.5`、`E_low=0.1`、`t=2…6`、每坐标半宽 `h=10^-3` 下，`ε_hide=6.3313465781×10^-4`；因此一个 `t=4` 权重不超过此阈值的低态可与单基态 baseline 同时落在居中的观测盒内。该 witness 的质量差为 `0.4 a_t m_pi`，大于冻结 `2C=0.058 a_t m_pi`。4,065 个解析 sensitivity cases 的 planned/valid/failed/abstained=`4065/4065/0/0`；物理 correlator/anchor receipts 仍为 `1/0/0/1`。图左显示加更多有限时刻可降低隐藏权重阈值，但只要各坐标留有正 slack，阈值仍大于零；图右显示阈值随盒半宽近似线性缩放。

![有限精度盒对低能态 overlap 的容许阈值](anchor_finite_precision_overlap_20261201_v1/overlap_visibility.png)

**解释和限制：**这是“存在一个低态 witness”的充分构造性屏幕，不求全局谱 identified set，也不声称实际生产置信盒包含这个示例谱。对真实数据，`s_t` 必须来自带同时覆盖、source identity、Markov dependence 与 TV 预算的 PP feature receipt；不能把逐时标准误、bootstrap 次数或 synthetic 半宽替代它。真实 overlap 下界必须按 `C_fold(4)` 权重定义并独立审阅；使用 `C_fold(0)` 或其他归一化的 receipt 需先传播转换误差。即使 `η>ε_hide` 排除了这一特定低态，其他多态 alias 仍须由全局 identified-set 求解排除。

**下一位执行者：**只在匹配 `S16T16, κ=0.14` 的获准、未封存 anchor source 到位后运行：① 导出同一 fixed reader 的 `C_fold(2…6)/C_fold(4)` 联合 outward box 和所有配置/block IDs；② 独立核对该 box 的同时覆盖、gamma/TV 与分母；③ 提供同归一化的地态权重 `η` 下界和 candidate-blind E-reference bridge；④ 对 box 内正谱可行集合给出可审的地态能量上下界。若 `η≤ε_hide`，相应低态 witness 保留；若 `η>ε_hide`，只标记该 witness 被排除，再继续全局求解。只有 identified-set 直径 `≤2C=0.058 a_t m_pi` 且独立 common-bias 收据满足合同，才允许此 anchor map 进入后续 IUT；否则保持 set-valued `A*` 并 `ABSTAIN/NOT_READY`。本项不改变 bounded block-risk estimand、物理评分、alpha 或数据授权；sealed inputs closed，GPU/QUDA 未启动。

### 2026-12-01 README 中 `legacy` 数据归档指针复核

README 原称旧实现、数据集和 benchmark 保存在 `legacy` 分支，并给出 `git switch legacy`。本轮核对当前 checkout 和两个配置 remote：`git branch -a` 没有 `legacy`，`git ls-remote origin refs/heads/legacy` 与 `git ls-remote fork refs/heads/legacy` 均无 ref；对 canonical upstream `Greyyy-HJC/LatticeArena` 的 GitHub Branch API 查询返回 **404 Branch not found**。因此该 README 命令在当前发布的 upstream/fork 中不可用；这只证明这两个 remote 当前没有该 ref，不能推断历史 archive 不存在于别处。

已在根 README 中把失效命令改成带日期的可用性说明，避免后来执行者按不存在的 ref 寻找数据。此次只查 Git ref/API 元数据，没有 fetch 旧 branch、打开任何 archive bytes 或读取 sealed split。当前 Pion worktree 的 `/data/jinchen/ensembles/S16T16` 与 `.cache/pion_projection/propagators` 仍不存在；已有结果是诊断报告，不能替代匹配的 raw gauge/propagator/PP/A4P、anchor、E-reference 或 configuration/block IDs。数据流：`README archive pointer -> local/remotes ref check -> upstream API 404 -> remove stale checkout command -> raw source receipt still absent -> preserve ABSTAIN/NOT_READY`。

**下一位执行者：**不要再尝试 `git switch legacy`。若 archive owner 提供另一个明确 URL/ref，先只检查文件树与 split/许可元数据，再确认其中有单独标注的 open/calibration `S16T16, κ=0.14` 包；在数据角色和 sealed 边界核实前不要 fetch 或读取内容。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 `codex/pion-framework` 公开分支的历史 pilot 与 raw-data 边界

补查发现配置 upstream 上还存在 `codex/pion-framework` 分支（branch head `9e70b801e4793488103e7f16dbe5ec310319dc9d`，2026-11-18；recursive tree `de681a875b7c5b294c5af7b86790ef29d16034c7`，`truncated=false`）。它保留 standalone agent/evaluation interface、pilot 源码和报告，是 README `legacy` 指针之外的可用开发材料；但 recursive tree 中没有匹配 `.pt/.h5/.hdf5/.npz/.npy/.nc/.bin/.dat/.tar/.zip` 的文件路径。该扩展名筛查只排除常见 bulk payload 路径，不证明外部数据不存在，也不把此分支升级成 archive。

公开 `doc/pion_projection_results.md` 声称 RTX pilot 使用真实 S16T16 configuration，固定 Wilson valence `κ=0.14`、局域源、反周期时间边界；但该报告同时记载 nominal correlated reference 的 approximate GOF 失败，参考窗口变化远超预设阈值，forward/backward 诊断也失败，因此所有候选 official score 都为 `null`。两份机器 summary 进一步显示 calibration protocol 并不相同：RTX split 为 development `0–29` / gap `30–34` / validation `35–49`，Kunshan split 为 `0–59` / gap `60–69` / validation `70–99`；二者 `reference_passed=false`、`score_status=unscored_reference_failed`。summary blob SHA 分别为 RTX `b45e2e1326f0d5fd40041e3e5a445caed8ee33b5`、Kunshan `3b394fd6677b3b51c887de00e96fdd23ca84ecf0`。

图文结果的数据流应按下列边界理解：

```text
公开开发分支 + 两份 pilot summary
  -> 可复用 evaluator / 识别 reference 失败与 split 差异
  -> raw gauge/propagator/correlator payload 与 source-bound anchor receipt 不在该树内
  -> 不能重建新 calibration，也不能充当独立 E-reference
  -> Pion physical denominator、anchor/common-bias 与依赖证据不变
```

这项检查更正了前一节 README 的表述：不是“完全没有其他公开分支”，而是“没有可替代 `legacy` 的 raw-data archive 链接”；根 README 已同步列出该 development branch 和 raw-data 限制。这里只读取了公开 GitHub tree、README/报告与 summary 元数据，没有下载、读取或解封任何原始/封存数据。Pion 仍 `NOT_READY/UNCERTIFIED`、physical denominator=`0/0/0/0`、`physical_score=null`、sealed inputs closed。

**下一位执行者：**可把该分支的 evaluator 和历史 pilot 当作复现软件/识别失败的背景；不能将两机器 summary 合并成一个 calibration sample，也不能以 score-null 的候选建立 anchor。只有 source owner 提供授权的 ordered configuration IDs、逐文件 checksum、PP/A4P raw correlators 或可重建 propagator/gauge bundle、split/candidate-blind 规则与独立 E-reference receipt 后，才从新鲜 source-bound snapshot 建立 reader 和 bounded block-risk calibration。未到位前停止重复扫描该分支，保留 abstain。

### 2026-12-01 历史 `β=6.0, 16³×20` quenched pion 数据线索及筛选风险

查到 Aoki、Kaneda、Ukawa 的[原始论文](https://arxiv.org/abs/hep-lat/9612019)。作者报告在 `β=6.0`、`16³×20` 上计算 quenched Wilson pion propagator，平均使用 10–20 个相隔 1,000 次 pseudo-heatbath sweeps 的配置，点源求解 residual 目标为 `10⁻¹⁰`。论文明确指出在若干参数区附近遇到 exceptional configurations，并将这些配置从 propagator average 中排除。

这比纯方法论文更接近 Pion 的物理链，但仍不是本任务输入：目标是 `S16T16`，该研究的 `N_t=20` 不匹配；论文没有提供可下载的逐配置 gauge/propagator/PP/A4P correlator bytes、configuration/trajectory IDs、hashes 或 split，也没有证明其样本覆盖本任务的 `κ=0.14`。其对 exceptional configurations 的排除尤其不能在新 calibration 中默默沿用：如需排除，必须预先定义失败/筛选规则、分母和 target ensemble 条件，否则会改变总体 estimand。文字诊断：`historical quenched β=6 pion study -> 16³×20 / 10–20 configurations / explicit exceptional-config exclusion -> no S16T16 bytes, IDs, or PP/A4P package -> archive lead only; do not import its average into anchor or score`。

**下一步：**只把此论文用于查找原始记录或核对老式 Wilson point-source 约定；不得用其已发表的 ensemble 平均替代独立 anchor、candidate-blind E-reference 或 bounded block-risk 输入。若合法原始包出现，先核对 geometry/BC、κ、每个配置 ID 与 sweep 间隔、exceptional-config 预先筛选及失败 denominator，再由 source-bound reader 复算目标 correlators。当前仅有文献元数据，没有原始样本 receipt；Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 exact `16^4, beta=6.0` quenched-gauge literature lead is not a Pion source

为核查是否存在几何相同的公开候选，补查了 de Forcrand 与 Pepe 的[原始论文](https://arxiv.org/abs/hep-lat/0008016)。论文报告 quenched SU(3)、`beta=6.0`、`16^4` 上 500 个 gauge configurations，并展示 Laplacian-center-gauge 的 `Z3` Creutz-ratio 分析。它只提供论文中的 ensemble/summary 信息；本轮没有发现该论文关联的逐配置 gauge-link 文件、ordered IDs/checksums、fermion solves 或 `kappa=0.14` 的 PP/A4P correlators。几何相符不构成 source identity，也不能从中心投影后的曲线逆推出未投影 links。

文字诊断：`published quenched SU(3) 16^4, beta=6.0 metadata -> no public raw-link/valence-correlator package found in this bounded search -> no PP/A4P/anchor/E-reference input -> no Pion reader invocation -> source gate abstains`。本节新增 source-lead screen `1/1/0/0`；符合本任务的原始 package intake `1/0/0/1`（planned/valid/failed/abstained）。这不是“全网不存在”的证明；没有下载或读取任何 archive。

这条线索最多能帮助未来辨认 pure-gauge archive，不能替代冻结的 `S16T16, kappa=0.14` valence source、candidate-blind anchor、独立 E-reference、ordered configuration/block IDs 与依赖/TV receipt。若之后找到可合法取得的原始 links，仍须确认 action、BC、IDs、hashes 和预设 split，再单独生成并验证 valence correlators；不能把该论文的已发表 Creutz summary 当作 Pion calibration。Pion 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 高统计 `16^4, beta=6.0` quenched Wilson gauge lead：需先找到 link package

补查 Boucaud 等人的[原始论文](https://arxiv.org/abs/hep-lat/0506031)：作者报告 quenched SU(3) Wilson gauge action，在 `16^4, beta=6.0` 上使用 1000 个配置；16⁴ 链先丢弃 10,000 lattice updates，再每 100 sweeps 分析一个配置，并施加 Landau gauge。与上一条 500-config 线索相比，这篇更明确报告了纯规范 Wilson 作用量、样本数和间隔，几何/耦合也符合本任务的搜索条件；理论上，若能取得完整 links，可在同一 gauge snapshot 上重新求 `kappa=0.14` 的 valence PP/A4P correlators。

目前检索到的是 ghost-propagator 论文与其汇总结果，没有该 1000-config 链的逐配置 link bytes、MC update IDs、checksums、split 或 PP/A4P/anchor/E-reference。Landau-gauge summary/ghost-propagator 数据不能替代完整链接；不把已发表 ghost 数据当成 Pion score。文字流：`quenched Wilson 16^4/beta=6.0 1000-config metadata -> raw links/IDs/hash absent in inspected public paper/search -> cannot run valence reader -> Pion source gate abstains`。source-lead screen `1/1/0/0`；匹配原始 package intake `1/0/0/1`（planned/valid/failed/abstained）。

**继续方案与停止条件：**只再查该论文/arXiv/CERN/公开数据目录是否关联 raw-link manifest；若没有，则停止此文献线，不用发表的关联函数或 ghost data 造一个 anchor。若 manifest 出现，先核 geometry/action/BC、1000 配置的顺序和保存间隔、数据许可与文件 hashes，再由 fixed reader 重算 `kappa=0.14` 的 PP/A4P；其独立 E-reference、anchor 目标桥及 gamma/TV 仍须各自通过冻结合同。未有原始包前，Pion=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 同几何早期 Wilson 论文的配置谱系去重

又核对了 Becirevic 等人的[早期纯规范格点论文](https://arxiv.org/abs/hep-ph/9810322)：正文报告 `beta=6.0` 的 `16^4` 与 `24^4` 计算各有 1000 configs，并采用 Metropolis/overrelaxation。2005 年 Boucaud 等人的论文则报告 `16^4, beta=6.0`、10000 updates 热化、此后每 100 sweeps 分析。两条记录的几何和配置数相符，但现有公开 metadata 没有 ordered configuration/update IDs、byte hashes 或源链交叉表；因此既不能认定为同一链，也不能认定为独立链，更不能把两篇的 1000+1000 计成 2000 个独立样本。

文字流：`1998 / 2005 exact-geometry literature metadata -> no shared or distinct IDs/hash -> do not pool counts or infer block independence -> neither source supplies S16T16 kappa=.14 PP/A4P, anchor, or E-reference -> Pion source gate remains abstained`。本节 metadata lineage screen `1/1/0/0`；匹配的 valence/raw-package intake `1/0/0/1`（planned/valid/failed/abstained）。下一步只有在出现可核验 archive manifest 时才做来源谱系比对；否则停止对这两篇文献重复检索。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 DESY `beta=6.0, 16^4` 高统计纯规范候选：配置数未对齐且无 raw links

进一步找到 Nakamura–Schierholz 的[2021 原始论文](https://arxiv.org/abs/2106.11369)：它明示 Wilson plaquette 纯 Yang–Mills、`beta=6.0`、`16^4`，当时报告 4,000 configs。作者 2025 年的[gradient-flow 文章](https://link.springer.com/article/10.1140/epjc/s10052-025-14743-4)则称 `16^4/24^4/32^4` 每个几何有 5,000 configs，同时声明该文没有新数据。DESY PUBDB 当前可见的该记录文件列表只有论文 PDF，没有逐配置 gauge-link payload/manifest；本轮未发现 IDs、sweeps、hashes 或许可信息。

这可能是后续增加的样本，也可能涉及版本/计数口径差异；现有材料不能判别。不得将 4,000 与 5,000 相加、与前述其他 `beta=6.0` 文献计数合并，或假设配置链独立。即使以后取得纯规范 links，它们也只可能帮助重建 gauge-side 几何诊断；本任务仍缺 `S16T16, kappa=.14` valence PP/A4P、独立 anchor、candidate-blind E-reference 及共同偏差/依赖收据。文字流：`2021 count=4000; 2025 count=5000 -> no raw-link manifest/IDs -> count and lineage unresolved -> no Pion valence/reference input -> abstain`。metadata discrepancy screen `1/1/0/0`，合格 Pion package intake `1/0/0/1`。除非出现可核验的配置 manifest，停止该条纯规范文献线；Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 Ohata–Suganuma `S16T16` 精确几何元数据仍不是 Pion 输入

补查 Ohata–Suganuma 的[原始 PRD 论文](https://doi.org/10.1103/PhysRevD.103.054505)及 [APS article page](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.103.054505)。论文 lattice setup 明确包含 quenched SU(3)、standard plaquette action、`16^3×16, beta=6.0`；link 变量取 periodic BC，生成阶段报告该 lattice 300 个 configurations、5000 sweeps 热化后每 500 sweeps 保存。后文的 propagator/local-condensate 分析另说使用 100 个 configurations；未见是哪 100 个的 ID 清单，因此 300 是生成数，100 是分析子样本描述，两者都不是本任务的可用 planned denominator。

文章用 Kogut–Susskind/staggered Dirac operator 研究 Dirac eigenvalue density 与 chiral condensate，不提供本合同需要的 Wilson-valence `kappa=0.14` PP-even/local-A4P-odd configuration-level arrays、anchor scalar、candidate-blind E-reference 或链依赖收据。APS 页面列出 article/PDF 和文章 figures；本次检查没有发现逐配置 link payload、archive manifest、IDs/checksums 或关联的数据附件。此处只限已检查页面/论文，不推出其他站点不存在数据。即使后续取得原始 gauge links，也须先核验许可、byte hashes、ordered IDs 与 split，再按冻结 reader 重算目标 valence correlators；不得把论文中的 KS/chiral-condensate 结果代入 Pion。

文字流：`exact S16T16 / beta6 / quenched / plaquette metadata -> 300 generated vs 100 analyzed, IDs absent -> no raw-link manifest or hashes in inspected article pages -> no Wilson kappa=.14 PP/A4P or independent anchor/E-reference -> Pion source intake 1/0/0/1 -> ABSTAIN`。该 lead metadata denominator=`1/1/0/0`；production source denominator 不增加。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 target-adaptive IUT 单尾 Markov LCB（显式 opt-in CPU 候选）

新增 [bounded_block_risk_iut_one_sided_diagnostic.py](bounded_block_risk_iut_one_sided_diagnostic.py)、[图文报告](bounded_block_risk_iut_one_sided_20261201_v1/README.md)，并在 Markov LCB helper 与 adaptive-support reducer 加入 deviation_tail="upper"。只做 decision-only 下界；默认仍为历史 two_sided，现有 reducer/证据适配器和冻结 estimand 不变。报告图同时比较 N 增长时的 LCB ceiling 与精确两态 Markov null DP 尾概率。

**推导：**对固定 null 的 LCB 错误放行只需要控制 planned score mean 的正向偏差。Paulin 非可逆 Bernstein 证明中的正参数 MGF 与 Chernoff/Markov 给出
P(S-E[S]≥u)≤exp[-u²γ/(8V_sum+20uCM/k_ps)]；因此从证明中的单尾事件直接取界时，用 log(F/α_stationary) 代替双尾并集的 log(2F/α_stationary)。这由 [Paulin, Theorem 3.11 proof](https://arxiv.org/html/1212.2015v5) 的正参数 MGF 推出；论文定理正文仍报告双尾式。IUT 联合放行不对两个分量再 Bonferroni：复合原假设下至少一个分量为真，联合放行蕴含该分量误放行。target set 的边际覆盖预算另计。初态 TV 仍按事件转移计一次，有限计划均值罚项仍是 2·lambda·TV，anchor/common-bias 保持原始 score 单位。

| 条件情景 | 双尾 | 单尾 opt-in |
|---|---:|---:|
| N=4000、gamma 下界 .20 的单位支持 Markov radius | .3200231 | .2787216 |
| 最乐观 LCB ceiling（无失败、C=0） | .0487356 | .0745490 |
| 压力情景（失败率 1%、C=.002） | .0342356 | .0600490 |
| 理想 ceiling 严格超过 .05 所需最小 N | 4036 | 3326 |

同一目标中点 m=1.55、M=.25、lambda=.625、alpha_score=.04、alpha_anchor=.01、TV=.001。两态负控取分数 ±.25、平稳正态概率 .60、转移 P01=3/25, P11=23/25（特征值 .8、精确 pseudo-gap .36；规划仅用 .20），对 N=4000 做确定性 DP。严格门槛下，单尾至少需 3804 个正态块；双尾需 4011 个、超过 N。初态概率 .599/.600/.601 的单尾误放行概率约为 1.7703/1.7723/1.7743×10^-78，总概率质量在 1 附近。图中单尾曲线较高；这只是已声明 toy chain 与公式的可行性屏，不是物理链覆盖率或功效证明。scenario+DP rows 为 205/205/0/0，物理证据 0/0/0/1，physical_score=null。

**实现约束与下一步：**理论审阅现已完成，适用条件和一侧 IUT 逻辑见下节。decision-only `iut_adaptive_support_receipt.py` wrapper 已把 caller 的完整 decision contract（含 `deviation_tail`、score map、family/alpha、计划块与 Markov/TV/anchor receipt hashes）连同 source snapshot、ordered config/block IDs、数组、valid mask 和 score schedule 一并绑定；默认双尾仍维持可复播基线。该 wrapper 不认证 source-specific reader/scorer 如何从 source bytes 推导数组，也不等同于 `apply_pion_statistical_evidence_gate` 或真实证据授权；不能以 toy DP 的极小概率替代真实依赖证明。下一步只用获准 open/calibration 的真实链构造 source-bound gap/TV/score-support 与 anchor/common-bias receipts，再做固定零假设与 IUT 双对照覆盖审计。若 receipt、独立 anchor 或目标数据缺失则 fail-closed，保持 NOT_READY/UNCERTIFIED、sealed data closed；不得用更多 synthetic 参数格升级物理结论。2026-12-02 在当前 PR #5 checkout 重跑四个定向文件共 **43 passed**；同日整套 `tests/` 为 **436 passed**。这些均是软件回归，不是链假设、覆盖率或物理输入证明。

### 2026-12-02 单尾 Markov LCB 定理与随机 target-interval IUT 复核

**理论边界（源文与推论分开）：**Paulin v5 Theorem 3.11 的 Eq. (3.26) 正文给出双尾界；其证明先对正 `theta` 建立指数矩上界，再用 Markov/Chernoff。对固定的上尾事件 `S-EπS≥u`，直接对 `exp(theta(S-EπS))` 使用同一正参数推导，Chernoff 优化后去掉的只有正、负尾并集产生的前因子 `2`：

`Pπ(S-EπS >= u) <= exp[-u² γps / (8 Vsum + 20 u C M/kps)]`

这一步是从论文证明推出的单尾推论，不是论文 Eq. (3.26) 原文另行陈述的单尾定理。条件为平稳、时间齐次 Markov chain，`γps>0`；固定预先定义的 `f_i∈L²(π)` 满足 `|f_i-Eπ f_i|≤C`；`kps` 是定义中的最小最大化整数，且 residue-class variance 和 `M` 按 Eq. (3.26) 定义/上界。见 [Paulin v5, Theorem 3.11 Eq. (3.26) 及证明](https://arxiv.org/html/1212.2015v5)。非平稳初态不是由该平稳式自动覆盖；烧入后要用 Proposition 3.15 Eq. (3.29) 的 whole-path event TV 转移，或另一个被源证据支持的方案。

当前 support-only helper 对每个 planned score 使用已声明支持 `[-1,1]`，故 centered bound `C=2`；按 gap 下界推出 `kps≤ceil(1/γps_lower)`，把每个 residue variance 保守放大到 `ceil(N/kps)`，由此令放大后 `M/kps=1` 并取 `Vsum≤N+kps−1`。代码再以 `kps` 上界构造半径。这些是**给定 gap、stationarity/chain、score 支持和时间索引合同成立时**的条件上界；函数本身不估计或认证任何一项。上尾 opt-in 只把 `log(2F/α)` 换成 `log(F/α)`；现有默认仍是双尾。

**IUT 与随机覆盖区间：**在固定真实参数 `θ*` 下，三分量联合通过要求每个 component 都通过。复合原假设为 component null 的并集；若任一 null 为真，联合通过蕴含该真 null 被误放行，因此每个固定 `θ*` 的 component test 可按自己的 pointwise alpha 检验，不再对 IUT 分量数做 Bonferroni。候选随机 target interval 的覆盖误差 `alpha_anchor` 另行预算。这里无需假设 anchor 与 score path 独立：若真实 `θ*` 固定，且区间具有声明的边际覆盖，则在覆盖事件上 `θ*` 落在区间内；凹 LCB 在区间的最小值不大于 `LCB(θ*)`，所以 joint release 蕴含固定 `θ*` 的 pointwise score event。失败概率可用 union bound 合并两项，不要求它们独立。这个论证要求物理目标参数固定，score schedule/map 在查看 scored path 前冻结，且区间覆盖和 pointwise score bound 各自有效；若 target 会随 score path 选择、目标参数本身由该路径定义，或只给条件/选择后覆盖，则当前论证不够，必须补 uniform/选择后控制或独立数据设计。

代码中的 TV 有两个不同位置：其一是以 `alpha_stationary=alpha_score-TV_cost` 把非平稳整条 scored-path 事件转成平稳尾概率预算；其二是对 `[-1,1]` score 的期望转移作 `2·TV` 均值罚项，映回原 score 单位时再乘 `lambda(t)`。前者控制事件概率，后者控制 estimand 均值偏移；不能省略其一来换取更大的 LCB。anchor/common-bias shift 保持原始 score 单位。多 endpoint 共用一次 TV 仅当 whole-path receipt 确实覆盖整个固定 score family；否则按每个 endpoint 的事件数支付。receipt hash 只标识输入字节，不证明其中的数学陈述为真。

```text
冻结固定目标 θ*、score schedule 与有限支持
  -> 真实链 source receipt 给出 γps / 初态 TV / block 与 stationarity 依据
  -> 对固定 θ* 的每个 IUT component 用单尾上界（不跨 IUT component Bonferroni）
  -> anchor interval 单独按其边际覆盖账评估；用 union bound 合并错误事件
  -> 在覆盖事件内取区间 concave-LCB 最小值；拒绝任何 score-path 后选 target
  -> 真实 anchor/common-bias 与 receipts 到位后才可接 production adapter
```

验证范围：本轮复核为源文/公式/实现审阅，没有改动 Pion 算法文件。现有测试检查双尾仍为默认、单尾 `log_tail` 恰少 `log(2)`、半径和 LCB 顺序、目标区间凹包络端点，以及有限态 toy-DP 阈值；PR #5 整套 `tests/` 在 2026-12-02 为 **436 passed**。它们不检验真实链的 pseudo-gap、`kps`、stationarity/TV、真实 anchor coverage、`C/R` 共偏差，也不证明 production 适配器已接通。Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；若无可审真实 source package，本理论线到此停止继续加 synthetic coverage 格子。

### 2026-12-02 单尾 decision-contract 的 source snapshot 往返回归

实现复核确认，目标区间 adaptive IUT 不是完全没有 immutable binding：独立的 `iut_adaptive_support_receipt.py` 已将完整 `decision_contract` 纳入规范化 payload。本轮再收紧 schema：`deviation_tail` 必须显式取 `two_sided` 或 `upper`，不再允许 receipt 依赖可变的函数默认值；若 runtime tail 与 captured contract 不同，wrapper fail-closed。往返回归验证：`two_sided` 和 `upper` 各自只有与匹配 receipt 一起提供才会运行，upper 实际半径的 `log_tail` 相对双尾恰少 `log(2)`。

文字流：

```text
captured source bytes + ordered config/block IDs + arrays/mask + frozen schedule + full decision contract
  -> canonical immutable binding receipt (requires explicit two_sided or upper)
  -> exact runtime comparison; any mismatch -> ABSTAIN
  -> matching upper-tail contract -> decision-only adaptive IUT reducer
  -> certified=false, physical_score=null; no production evidence gate crossed
```

边界：该 wrapper 的返回明确标记 `authority_authenticated=false`、`reader_derivation_authenticated=false`；它分别绑定 source 与数组的字节身份，但不证明 source-specific reader 确实由该 source 生成了这些数组。`apply_pion_statistical_evidence_gate` 仍是独立的统计证据元数据 gate，不执行此 reducer，也没有将 upper-tail decision route 变成 production certification。因此本地实现边界已补齐为“有 receipt-bound decision-only wrapper；无经认证的 source derivation / production gate integration”，不是生产工作流完成。

新增回归覆盖合法 upper-tail 往返、two-sided/upper receipt 错配、缺失 tail 与不支持 tail 拒绝。reader-wrapper 两个定向文件 **17 passed in 0.11 s**；PR #5 全套 `tests/` **439 passed in 9.04 s**。这些只证明软件绑定和转发行为；Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 Pion anchor 路线分层与有限计划 TV 均值偏移界

本节约束两类不同的 anchor 推断，不用一个“anchor 与 score 必须/不必独立”规则覆盖所有路径：

| 路线 | 随机 anchor 与 scored path 的关系 | 仍需的条件 |
|---|---|---|
| 历史 scalar-anchor / conditional score 路线（本 TODO 开头的设计输入） | 保留其原合同中的 anchor/map 条件独立或条件有效性 receipt；不能把新 IUT 结论倒灌并删除旧门 | source-bound scalar map、support、`C/R` 共同偏差界、独立性/条件 Markov 有效性 |
| 固定真目标 `m*` 的随机 target-interval IUT（上节） | 可共用数据；IUT 论证只需 `m*` 固定、score map 全域预先冻结、target interval 对 `m*` 有无条件边际覆盖、每个固定 `m*` 的 pointwise score bound 有效 | 若 map/目标定义在查看 scored path 后变化，改用 uniform/selective 控制或独立设计；仅有条件/选择后覆盖不够 |

平方损失的目标质量到 score 桥也要避免重复扣款。若 `Z(m)=clip(((m-y_ref)^2-(m-y_cand)^2)/R²,-1,1)`，anchor center 为 `m_anchor` 且 `|m_anchor-m*|≤B`、`|y_ref-y_cand|≤R`，则

```text
|Z(m_anchor)-Z(m*)| <= 2 |m_anchor-m*| |y_ref-y_cand| / R² <= 2B/R.
```

若 anchor 区间 `A*` 已对同一 `B` 扩宽至覆盖固定 `m*`，固定目标 IUT 不再额外扣这一次 `2B/R`；若使用旧 scalar conditional route，则按其冻结合同传播该桥，不得静默删掉。Clipping 是 1-Lipschitz，所以不会放大上述平方差变化。

**TV 两本账：**现有 `post_burn_in_tv` 计算正确地区分了概率事件账与有限计划 estimand 偏移账。其一，若以平稳链尾界控制 scored-path 事件，实际路径 law 与平稳路径 law 的全变差至多由首态 law 给出；对同一完整路径和预先冻结的事件族，whole-path receipt 可以把这项放在联合事件上只付一次 TV，未证明共享路径时继续逐 endpoint 付费。其二，若目标是当前有限计划的非平稳期望均值，设第 `i` 个 scored block law 为 `ν_i`、平稳 law 为 `π`、预先固定 score 为 `f_i`，则

```text
| N^-1 Σ_i E_{ν_i} f_i - N^-1 Σ_i E_π f_i |
  <= N^-1 Σ_i osc(f_i) * TV(ν_i, π)
  <= (2/N) Σ_i δ_i,    δ_i >= TV(ν_i,π),  f_i in [-1,1].
```

在 adaptive-support score 中映回原始单位时，再乘对应 `lambda(t)`。当前统一 `2*TV`（再乘 `lambda`）是取每块 `δ_i<=TV_initial` 后的保守特例；若后续要收紧，必须提供逐 scored-block TV 序列及其 source-bound receipt，说明实际 block 起点、保存间隔、burn-in、冻结 updater 和目标 law。仅凭 pseudo-spectral gap `gamma_ps` 不能自动推出 TV 衰减率；需独立的 contraction/初始密度界或直接的逐块 TV 上界。若另立“平稳均值” estimand，可不扣有限计划均值偏移，但必须改版合同，不能与当前有限计划 estimand 混用。

文字流：

```text
固定 m* + 预冻结全域 score maps
  -> anchor set 只承担边际 miss alpha_anchor；固定目标 IUT 可共依赖
  -> 每个固定 m* 的 Markov 尾事件 + 同路径 TV transfer
  -> 若估计当前有限计划均值，再扣 N^-1 Σ osc(f_i) δ_i
  -> anchor/common-bias score bridge 独立核算；已并入覆盖集合的同一桥不重复扣
  -> scalar-anchor 旧路线保持原 independence/conditional gate；IUT 不能替代它
```

截至该节形成时，只补齐理论合同和下一步输入形状，没有修改 reducer；当时计划的逐 block `delta_i` opt-in 已在下节实现。scalar TV 路径仍是默认，且没有真实逐块来源前不得把 synthetic receipt 当作可用校准。该节形成时 PR #5 最近全套回归为 **439 passed**；当前更新后的全套回归另记于下节。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-02 逐 scored-block TV 均值偏移的 opt-in reducer

新增 `conditional_block_risk_markov_lcb(..., per_block_tv_receipt=..., planned_block_ids=...)`。旧 scalar 路径保持默认；若显式传入 v2 receipt，则只将有限计划均值偏移从 `2*delta_initial` 换为 `2/N * sum_i delta_i`。事件概率转移仍按现有 `family * initial_law_tv_bound` 扣 alpha；逐块边际 TV receipt **不**允许缩小这个 joint/path event 账。失败 block 仍留在全计划 `N` 和有序 ID 中，分数按原规则编码，不能从序列中丢弃。

v2 receipt 固定字段包括 schema/scope、target-law ID、burn-in、ordered block IDs、覆盖完整 planned set 的 `tv_upper_bounds`、bound-source SHA-256 与 receipt SHA-256。helper 将除 `receipt_sha256` 外的规范化字段以排序键、紧凑 UTF-8 JSON 编码，并重算摘要；内容被更改但保留旧摘要会 fail-closed。调用方还必须提供 source-specific reader 验过的 bound-source digest，且与 receipt 中的来源 hash 完全相等；缺失或错配都拒绝。它仍不认证 issuer、source bytes、上界推导或 reviewer。reader 必须从同一不可变 snapshot 产生 ordered IDs 和完整 planned bounds，并独立审阅上界推导；不能把内容摘要或字符串相等当授权/科学证明。若 bounds 依赖已观察 scored path，或只对成功 blocks 有值，必须拒绝使用/abstain。

文字诊断（synthetic receipt only）：

```text
planned IDs: [b1,b2,b3,b4]，valid/failed = 3/1
per-block marginal TV upper bounds: [.005,.003,.001,.002]
mean-shift = 2/4 * sum(delta_i) = .0055
scalar event transfer = F*delta_initial = 2*.005 = .01
stationary score alpha = .04-.01 = .03  (unchanged by the mean-shift refinement)
```

测试 [`test_pion_per_block_tv_mean_shift.py`](../../tests/test_pion_per_block_tv_mean_shift.py) 与既有 Markov helper 测试定向共 **30 passed**，包含“字段被改但保留旧摘要”负控；PR #5 当前全仓 `python -m pytest -q tests` 为 **450 passed in 8.87 s**；`py_compile` 与 `git diff --check` 通过。bound-source hash 与签发方仍是合成占位值，测试只验证内容绑定、公式和软件分支，没有 Pion chain 数据，也没有估计任何 `delta_i`。真实 source-bound block law receipt、独立 gap/TV、anchor/reference/C/R、production evidence adapter 仍未完成；Pion 继续 `NOT_READY/UNCERTIFIED`、物理分母不变、`physical_score=null`、sealed inputs closed。

### 2026-12-02 逐块 TV source snapshot reader 接入

新增 [`per_block_tv_source_reader.py`](per_block_tv_source_reader.py)，将上一节仍留给未来 reader 的人工 source-hash 参数接到统一 `SourceByteSnapshot`。reader 只从 snapshot 捕获的 bytes 解析严格 JSON，要求 schema=`pion.per-block-tv-bounds-source.v1`，且 `scope`、目标 stationary-law ID、burn-in、完整有序 planned block IDs 与 runtime 一致；所有计划块须有有限 `[0,1]` 的边际 TV 上界。它对原始文件 bytes 求 SHA-256，生成 v2 receipt，再将同一 digest 与有序 IDs 交给 `conditional_block_risk_markov_lcb`。whole-path 初始 TV 概率账仍单独由 scalar `initial_law_tv_bound` 控制，逐块界只改变有限计划均值偏移。

文字流程：

```text
externally pinned expected digest -> SourceByteSnapshot captures exact TV JSON bytes
  -> strict parser checks schema / target law / burn-in / all ordered planned IDs / all bounds
  -> exact captured-byte SHA-256 enters v2 receipt
  -> reader supplies same digest and runtime score-block IDs to Markov LCB
  -> any missing file, digest mismatch, malformed field, wrong order/law/burn-in -> ABSTAIN
```

定向 [`test_pion_per_block_tv_source_reader.py`](../../tests/test_pion_per_block_tv_source_reader.py) 与既有 [`test_pion_per_block_tv_mean_shift.py`](../../tests/test_pion_per_block_tv_mean_shift.py) 共 **15 passed**；涵盖合法 4-block synthetic source、未捕获文件、错误哈希、目标 law/burn-in/ID 顺序错配、重复 JSON key、溢出数值、Boolean 伪装数值和 scalar event-TV 账不变。此改动后的完整 Pion `python -m pytest -q tests` 为 **454 passed in 8.62s**；`py_compile` 与 `git diff --check` 通过。reader 明确返回 `authority_authenticated=false`、`tv_bound_derivation_authenticated=false`：byte binding 不证明签发者身份、`delta_i` 数学推导、block-law 假设或独立 reviewer。所有输入都是 synthetic JSON 和人为 score；没有真实 Pion chain、anchor、reference、GPU/QUDA 或 sealed split，production evidence adapter 仍未获证据级接线。

下一步仅需在获准 source package 到位后，把真实 block manifest 与 TV 上界 exporter 固定为该 schema，并审阅 updater、目标 law、保存时间、transition clock 与每块首态对应关系；优先从受证的 `m`-step $L^2(\pi)$ 收缩和初始密度界推出 `delta_i <= min(delta_initial, M beta^floor(s_i/m)/2)`，否则要求 source 直接给逐块保守上界。若不能证明跨整条 scored-path 的初态 TV，仍不得用这些边际 `delta_i` 降低 event-probability alpha 账。anchor `.99` 覆盖、`C/R` 共偏差、候选盲 E-reference 与独立 review 仍是各自的生产门；缺项继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

#### 可替代依赖校准：独立完整运行作 cluster

若未来能证明 `K` 条完整运行/stream 相互独立，可把每条 run 内所有预先计划 block 的均值作为一个落在 `[-1,1]` 的 cluster 统计量 `V_k`，对 run `k` 的计划块数给固定权重 `w_k=n_k/N`。即使一条 run 内部任意相关，有限计划均值

```text
theta_N = sum_k w_k E[V_k]
LCB = sum_k w_k V_k - sqrt(2 log(1/alpha_score) * sum_k w_k^2)
```

在 cluster 间独立时由加权 Hoeffding 覆盖；不需要流内 pseudo-gap 或 per-block TV。等长 run、`alpha_score=.04` 下，若要求浓缩半径不超过 `.05`，需 `K >= ceil(2 log(1/.04)/.05^2) = 2576` 条独立完整 run。此数只是公式规划，不是推荐的可行生产预算；现有 Pion 单链/20 个候选块并不满足独立-run 条件。anchor 区间 `.99` 边际覆盖和固定 `m*` / map 冻结仍独立核算；若 run 间共用 adaptation/RNG/状态或按结果筛选，不能套用该界。

若维持单 Markov stream，则更实用但更强的逐块条件是：对同一目标平稳 law `pi`，有已审的 `m`-步伴随转移收缩 `|| (P*)^m g ||_{L2(pi)} <= beta ||g||_{L2(pi)}`（`g` 为零均值，`beta<1`），并由真实初始密度 receipt 给出 `||d nu_0/d pi - 1||_2 <= M`。当 block `i` 首个被计分状态距该初态有真实 `s_i` 次 transition 时，Cauchy–Schwarz 与 TV 定义推出 `TV(nu_i,pi) <= min(delta_initial, M beta^floor(s_i/m)/2)`；每个非重叠 block/path 映射对 TV 不增加。pseudo-gap 数字本身、保存间隔或 empirical ESS 不能提供 `M` 或 `s_i`，也不能证明 updater 在整个过程固定。故 run-cluster 和收缩两条路都只补齐可执行理论方案，不能填补当前 anchor、candidate-blind E-reference、`C/R<=0.01` bridge 或 source identity receipts。


### 2026-12-02 公共 archive 元数据筛查：S16T16 raw package

补查了两个与 β=6.0 quenched source 相关的公开目录，目的是确认是否能直接补齐 Pion 的 16³×16、Wilson、κ=0.14 E/anchor/source package。

- [JLDG/ILDG dataset registry](https://www.jldg.org/ildg-data/) 说明可经 QCDml/LFN 目录查询数据，但下载面向 ILDG/JLDG VO 成员；页面列出的 ensemble 是 2+1 或 two-flavor full-QCD/improved-action 系列，没有列出本合同要求的 quenched Wilson β=6.0、16³×16 package。
- [DESY Shared Lattices historical index](https://www.desy.de/user/projects/Lattice/SharedData.html) 列有 quenched β=6.0 的 16³×24（100 configurations）和 16³×32（149 configurations），并将数据可用性表述为需联系确认；该页没有 Nt=16 payload、配置 IDs 或 hashes。它们不能代替本任务的 E-chain/anchor/PP/A4P source。

文字流与分母：JLDG current registry → listed actions/flavours and access route do not match S16T16 quenched Wilson contract；DESY historical index → nearest β=6 quenched entries are Nt=24/32 metadata, no Nt=16 raw IDs/hash → matching task-source package planned/valid/failed/abstained = 2/0/0/2 → no source bytes consumed; no denominator added; keep NOT_READY/UNCERTIFIED.

前两项是目录页面直接支持的事实；“不匹配当前合同”是依据 action/flavour/geometry 作出的判断，不推出这些原始配置在任何其他 archive 都不存在。没有下载数据或联系所有者。下次若出现明确许可的 package，只先核对 QCDml/manifest、action、BC、κ、完整配置顺序、split、hash 和数据角色，再由现有 snapshot reader 接入；已发表均值或目录计数不能补成 E-reference、anchor coverage、依赖/TV 或 common-bias 收据。


### 2026-12-02 同几何纯规范论文只能作为潜在 gauge-source lead

将目录筛查与一篇可访问的原始论文交叉核对：[Nakamura–Schierholz, arXiv:2106.11369v4](https://arxiv.org/abs/2106.11369) 报告 Wilson plaquette 纯 SU(3)、`β=6.0`、`16^4`；该版本称 `16^4` 有 4,000 个配置，而 `24^4/32^4` 各有 5,000 个。相关[2025 后续论文](https://doi.org/10.1140/epjc/s10052-025-14743-4)又称 `16^4/24^4/32^4` 各 5,000 个，并写明本文没有新数据集。两处统计数差异没有在页面上解释，不能合并、相加或据此推断链的身份/独立性。

`16^4` 的几何/作用量是可供未来检查的候选，但本次查看的论文和目录没有提供逐配置 gauge-link bytes、ordered IDs、checksums、κ=0.14 的 PP/A4P correlators 或候选盲 split。若以后取得可审且许可明确的 links，它最多先作为重新生成价夸克观测量的输入候选；仍须按本任务的 source receipt 重建块依赖、anchor 覆盖及 `C/R` 共偏差，不能把纯规范论文的配置数或其发表均值当作这些证据。

文字诊断：`纯规范论文 β6/16^4 metadata -> bytes/IDs/hash 与链身份缺失 -> 无 κ=.14 correlators、独立 block/anchor/C/R receipts -> Pion production input remains NOT_READY -> physical_score=null`。这次没有消费物理 bytes，也没有改变生产分母；它只细化了“可能从何处继续找 gauge source”，并不改变 sealed inputs closed。


### 2026-12-02 JLDG faceted QCDml API 的精确几何查询

为了避免只凭首页摘要判断目录覆盖范围，我按[JLDG Faceted Navigation](https://www.jldg.org/facetnavi/) 页面内嵌的 facet/query API 直接 POST `size=16/16/16/16` 到 ensemble 查询端点：返回 **0 条 ensemble**；当前可选 size facet 也没有该精确几何。文字结果：

| 查询 | 返回数 | 对 Pion 合同的含义 |
|---|---:|---|
| `size=16/16/16/16` | 0 | 该目录没有列出目标几何的 QCDml ensemble；因此不能从该目录取得 candidate-blind `κ=.14` correlator source |
| 论文 `16^4, β=6.0` 元数据 | 1 条文献线索 | 只能作为未来追 raw links 的候选；不是 JLDG QCDml/LFN record，也不提供独立块、anchor 或 `C/R` bridge |

这是对 JLDG 当前 facet catalog 的可重复筛查，不证明其它目录/持有人没有该 ensemble。API 的 QCDml/LFN 元数据也不是 gauge payload。原始 bytes、ordered IDs/checksums、价夸克观测量、依赖/TV、anchor 覆盖及 common-bias 仍缺；没有新增物理输入或 measurement denominator，Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-02 NERSC 几何相似 benchmark lattice 的排除诊断

检查了 [NERSC 公共 MILC_lattices 目录](https://portal.nersc.gov/project/m888/apex/MILC_lattices/)的 [README](https://portal.nersc.gov/project/m888/apex/MILC_lattices/README) 与两个小型 metadata 文件：[16⁴](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x16.chklat.info) 和 [16³×32](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x32.chklat.info)。README 将目录定义为 Crossroads/NERSC-9 benchmark restart lattices；metadata 报告 Gauge-plus-fermion、Symanzik 1×1+1×2+1×1×1 gauge action、HISQ dynamical quark loops、β₁₁=6.3、flavors 2+1。虽然含 16⁴ 几何，仍不是目标 quenched Wilson β=6.0 / valence κ=.14 source。

| inspected metadata | size | observed contract | Pion disposition |
|---|---:|---|---|
| 16⁴ `.info` | 566 B | Symanzik + HISQ, β₁₁=6.3, dynamical 2+1 | exclude: wrong action/sea content/coupling; no κ=.14 PP/A4P or anchor receipt |
| 16³×32 `.info` | 567 B | same action family/β/flavors | exclude: wrong geometry for Pion plus same physics mismatch |

只读了 README 与 metadata，没有下载 18/36 MB binary lattices，也没有新增生产分母。文字流：`NERSC benchmark index -> metadata confirms HISQ dynamical β=6.3 -> exact-size resemblance but target action/flavor/β mismatch -> no Pion chain/anchor evidence -> remain NOT_READY/UNCERTIFIED`。

### 2026-12-02 CCS/LQA 历史目录线索：CP-PACS full-QCD 条目不满足 Pion source contract

检查了 CCS 的[当前数据库索引](https://www2.ccs.tsukuba.ac.jp/ccs/databases/index-e.html)：其 “Lattice QCD Archive” 链接指向 JLDG。再回看 CCS 的[历史 LQA 报告](https://www2.ccs.tsukuba.ac.jp/projects/ILFTNet/kyoten06.pdf#page=39)：Table 12 列出 CP-PACS **N_f=2 full QCD**，RG-improved Iwasaki gauge action 与 tadpole-improved clover quark action；其中一行是 **16³×32, β=1.95, c_SW=1.53, a=0.1555(17) fm**。相邻的旧站点截图显示 **LQA-ensemble-16**、788 configurations（[报告第 41 页](https://www2.ccs.tsukuba.ac.jp/projects/ILFTNet/kyoten06.pdf#page=41)），但截图没有展示该 ID 的 QCDml 参数，也没有证据把它唯一映射到 Table 12 的某一行。不得把 ID 后缀 16 当作 16⁴ 几何，也不得把截图数目当作当前可下载的 788 个独立配置。

这条线索与 Pion 的 **S16T16 quenched Wilson / β=6.0 / valence κ=0.14** 合同不符：目前确认的是 full-QCD/Iwasaki/clover 的历史 metadata，且几何关联未核实；没有可审计的原始 links、ordered configuration/trajectory IDs、checksums、PP-even/A4P-odd correlator payload、独立 E-chain、anchor scalar-map/support/common-bias C receipts。即使将来找回对应链接，也必须先核对 QCDml 与字节级 manifest，不能直接喂给当前 bounded block-risk calibration。

文字流程：旧 LQA 截图 ensemble-16 / 788 → 同报告 CP-PACS N_f=2 Iwasaki/clover 表 → ID 与具体表行未绑定、参数合同不符 → 无 raw links / valence correlators / IDs / hashes → Pion source intake 1/0/0/1 → ABSTAIN。本次 metadata lead screen 为 1/1/0/0；匹配 Pion package intake 为 1/0/0/1（planned/valid/failed/abstained）。生产测量分母、独立块数、anchor 覆盖和 common-bias 证据均不变；保持 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。

下一位执行者不应重复搜索这张历史截图。只有取得可审阅的 LQA/JLDG QCDml ensemble XML、LFN/许可信息及逐文件 manifest 后，才继续判定；如 VO 认证挡住公开查询，就记录为 access boundary，转回已有 quenched Wilson 16⁴, β=6 raw-link 候选线索，不从旧网页推造配置身份或独立性。

### 2026-12-02 JLDG 当前 CP-PACS 条目核实：full-QCD 数据不能代用 Pion 输入

[JLDG 当前目录](https://www.jldg.org/ildg-data/index.html)列出七组 two-flavor 或 2+1-flavor full-QCD 数据。[CP-PACS N_f=2 详情](https://www.jldg.org/ildg-data/CPPACSconfig.html)明确为 RG-improved gauge + mean-field improved clover、HMC 生成；β=1.95 条目是 16³×32、c_SW=1.53，κ=.1400 的 series A/B 分别列 294/305 个配置。旧 LQA 截图里的 788 configurations 未与当前 CP-PACS QCDml/LFN 或 A/B series 绑定，不能据此推断几何、当前可下载数或独立样本数。这不是 Pion 所需 quenched Wilson S16T16 (16³×16), β=6.0, κ=.14 PP/A4P E-chain，也不提供 score/anchor block independence、gamma/TV、anchor-map 或 C bridge。

文字诊断：JLDG inventory (7 full-QCD datasets) → CP-PACS β=1.95 / 16³×32 / κ=.1400 A/B=294/305 → flavor/action/N_t mismatch → 788-count lineage unresolved → 无目标 PP/A4P、gap/TV 与 anchor/C 收据 → Pion package intake 1/0/0/1。无生产数据或 denominator 增量，封存门不变。


### 2026-12-02 Zenodo qcdML 记录的 S16T16 来源筛查

直接核对 [Zenodo `ens_001`](https://zenodo.org/records/15018324) 与 [Zenodo `ens_004_selected`](https://zenodo.org/records/17494830) 的公开记录页及 QCDML metadata。`ens_001` 页面将其描述为 quenched QCD machine-learning ensemble，几何是 `8^3×16`、plaquette gauge action `beta=6.0`；algorithm 字段原文为 `SU(2) heat bath`，这里只记录该元数据标签，不据此推断 gauge group。文件 `ens_001_pt.zip` 页面标为 22.6 GB，许可 CC BY 4.0。它的空间几何不符目标 `16^3×16`，也未提供本任务所需 `kappa=.14` 的 PP-even/A4P-odd correlators、candidate-blind E-reference 或 anchor receipt。

`ens_004_selected` 明确标为 machine-learning purposes 的 selected configurations，几何为 `16^3×32`、plaquette `beta=6.0`，也不是本任务 `N_t=16` 的输入。Zenodo REST API 此次 `rqcd qcdML` 查询返回 8 条，其中本次识别到两个相关 gauge-data 记录（以上两条）；字面 `ens_002/ens_003/ens_005` 查询没有返回记录。这是当前 Zenodo API 搜索结果，不代表其它 archive 或非索引对象不存在。

文字流程：`Zenodo qcdML catalog -> ens_001: 8^3x16 / beta6 / 22.6-GB record; ens_004_selected: selected 16^3x32 / beta6 -> geometry/role 不满足 S16T16 PP/A4P + candidate-blind reference -> 两个 task-source intake 均 abstain -> 不下载 payload、不新增 score/reference/chain denominator`。metadata lead screen=`2/2/0/0`；与当前 Pion 合同匹配的 package intake=`2/0/0/2`（planned/valid/failed/abstained）。没有读取 gauge payload 或 sealed split。

后续执行规则：不重复查询这两个 Zenodo ID，也不下载仅因 `beta=6` 相同的 `ens_001`/`ens_004_selected` 来填 source gate。只有新出现的明确许可、`16^3×16` quenched Wilson QCDML/LFN record 与完整 manifest/ordered IDs，才重新审查；即便取得 raw links，仍须单独生成 `kappa=.14` PP/A4P 原始 correlators、reference coverage、gap/TV、anchor 与 common-bias `C/R` receipts。状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 target-adaptive support 下的独立完整-run 依赖方案

现有“独立完整运行作 cluster”方案用通用 `[-1,1]` 支持；若 frozen score map 已有可核的 target-specific 支持，可不损失覆盖地收紧 concentration 规划。对固定目标坐标 `t`，若每个计划分数（失败仍按合同记为 `-1`）落在 `[-1,M(t)]`，第 `k` 条相互独立完整 run 的计划块均值为 `V_k(t)`、块数为 `n_k`，并令 `w_k=n_k/N`，则

```text
theta_N(t) = sum_k w_k E[V_k(t)]
LCB(t) = sum_k w_k V_k(t)
          - (1+M(t))*sqrt(log(1/alpha_score) * sum_k w_k^2 / 2)
          - anchor/common-bias shift(t)
```

这是 cluster 间独立的加权 Hoeffding 界；每条 run 内可任意相关，无需假定单链 pseudo-gap、ESS 或 bootstrap 的独立块。对应 `N_eff,cluster=1/sum(w_k^2)`；若 score map 使用已有 adaptive support `M(t)=max(t^2,(1-t)^2)`，且 mean-score 项对 `t` 仿射、其余误差扣项固定或凸，则 LCB 对 `t` 为凹，完整的 99% anchor interval 上最小值可由两个端点给出。若实际桥项不满足该凸性，必须对整个区间做向外最小化，不能沿用端点简化。

仅作量级示例：在 `t=0.5`，`M=0.25`；即使把所有计划分数都设在理论最大值 `0.25`、失败率与 anchor/common-bias 额外扣项均为零、`alpha_score=.04`，要使独立-run Hoeffding 半径不超过 `0.25-.05` 也至少需 `N_eff,cluster=63` 个等权独立完整 run。真实均值低于最大值、存在失败或非零桥界都会提高所需数；这是最乐观的必要量级，不是生产样本量建议，也不采用 `t=1.55` 等未先转换到 score-map 坐标的数值代入此例。

图文诊断应把 `N_eff,cluster`、每条 run 的 planned/valid/failed/abstained、失败率、anchor interval 两端的 worst LCB 和 `.05` 门槛画在同一图中；同时做两个来源负控：把一条 run 的 block 切碎并伪装成多个 ID，或让不同 run 共用状态/自适应参数/RNG stream，都必须拒绝独立性声明。该路线只替代 score-chain 的 Markov dependence receipt；不自动满足 anchor 与 score 的跨源依赖条件、不生成 E-reference、不证明 `C/R` common-bias、也不认证 target set coverage。若 run-level source manifest、独立性 review 或其中任一 anchor/reference bridge 缺失，保留原 Markov route/`ABSTAIN`，bounded block-risk 与 `NOT_READY/UNCERTIFIED` 状态不变。
### 2026-12-02 固定 score 全域振幅收据：收紧有限计划均值偏移

已有 per-block marginal-TV v2 收据只把 score range 固定为 [-1,1]，因此有限计划均值偏移使用 2/N * sum_i delta_i。我补了独立、向后兼容的 v3 分支：它要求一个对同一冻结 score map、覆盖整个状态空间且包括失败编码值的全局振幅界 c in [0,2]，以及 score-contract ID/hash；修正项变为

```text
|N^-1 sum_i (E_{nu_i} f - E_pi f)| <= c/N * sum_i delta_i
```

非负乘积和以精确有理数累计，转成 binary64 时向上舍入。v2 仍使用通用 c=2。v3 只是用较紧的同一固定函数全域振幅降低有限计划均值偏移；它没有把逐块 marginal TV 当成整个 block path 的 TV，也没有降低 Markov tail event 的 family * initial_law_tv_bound alpha 扣减或 Bernstein 半径。v3 因此不需要把逐块 c_i 接入时变分数的 residue-MGF 定理；若未来提出各 block 不同的 c_i/score functions，必须先单独推导并审阅适用的时变集中界。

合成算术示例（非 Pion 观测）：四个 planned blocks 取 delta=[0.005,0.003,0.001,0.002]，均值为 0.00275。v2 使用 c=2 得有限均值修正 0.0055；假设一个未来独立证明的全局 c=1，v3 得 0.00275；c=0.5 时得 0.001375。同一示例的 familywise event cost 仍是 2*0.005=0.01，不因 v3 改变。当前真实 score map 尚无这类全域 c<2 证明；该示例只验算公式，不能声称 Pion 界变紧或覆盖率改善。

文字流程：

```text
冻结的 score-map bytes + failure coding
  -> 独立证明全状态空间 oscillation <= c (含失败分数)
  -> TV source bytes 提供每个 planned block 的 delta_i 与完整有序 IDs
  -> v3 reader 核验 score-map ID/hash、全域 c、目标 law/burn-in/IDs
  -> exact rational upper sum c * sum(delta_i) / N -> outward binary64
  -> 只替换 finite-plan mean-shift ledger
  -> 保留 full-path event-TV alpha cost 与旧 Bernstein tail radius
  -> 任一边界缺失/版本不符/实际只凭 observed score 估 c -> ABSTAIN
```

实现位于 [bounded_block_risk_markov_gap.py](bounded_block_risk_markov_gap.py) 与 [per_block_tv_source_reader.py](per_block_tv_source_reader.py)，定向测试 [test_pion_per_block_tv_mean_shift.py](../../tests/test_pion_per_block_tv_mean_shift.py) + [test_pion_per_block_tv_source_reader.py](../../tests/test_pion_per_block_tv_source_reader.py) 为 **22 passed**；覆盖 v2 兼容、v3 精确修正、planned failure 分母、事件 alpha 不变、坏范围/Boolean/错 hash/错序 fail-closed。它们是 schema/公式 CPU 检查，不认证 c、delta_i、stationarity、审阅独立性或 anchor bias。生产 evidence adapter 仍没有 source-authorized score/TV receipt，且完整 E-reference、gap、anchor coverage、C/R bridge 均缺；bounded block-risk 仍是独立 estimand，Pion 继续 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。


### 2026-12-02 独立完整-run Hoeffding 方案的计算器与量级诊断

把上一节的 target-adaptive support 推导落实成纯 Python calculator：[独立 run Hoeffding reader/planner](independent_run_hoeffding.py)，其独立结果在 [`independent_run_hoeffding_20261202_v1/`](independent_run_hoeffding_20261202_v1/)。对 target `t∈[0,1]`，固定 score 区间为 `[-1,M(t)]`、`M(t)=max(t²,(1−t)²)`。若第 `k` 个完整 run 计划 `n_k` 个块，`w_k=n_k/Σn_k`，则计算

```text
N_eff,cluster = 1 / Σ_k w_k²
rho_H = (1 + M(t)) * sqrt[ log(1/alpha_score) * Σ_k w_k² / 2 ]
LCB = Σ_k w_k * Vbar_k - rho_H - b_anchor/common(t)
```

reader 要求运行 ID 唯一、每个 run 的每个计划块都有显式记录；`valid` 分数必须在 `[-1,M(t)]`，显式 `failed` 块只能以 `score=null` 输入并由 reducer 固定编码为 `-1`。缺失块、`abstained`、重复 ID、越界分数不被改写成失败分数，而是直接 abstain。报告分别给 planned/valid/failed/abstained block denominator 与 complete-run denominator，且 `independence_authenticated=false`、`anchor_bridge_authenticated=false`、`physical_score=null`。

量级表使用 `alpha_score=.04`、条件阈值 `.05`，只是假设均值情景而不是样本估计：在 `t=.5`，`M=.25`；理想上界均值 `.25` 且 `b=0` 仍需 63 个等权独立完整 run 才使 Hoeffding 半径不超过 `.20`。再扣一个假设的 `.05` anchor/common-bias bound，需要 112 个；假设均值 `.15` 且 `b=0`，则需要 252 个。`planning_grid.csv` 覆盖 `t=0,.125,…,1` 的 support 上界均值、`0.75M(t)` 与固定 `.15` 三种条件情景；[`README.md`](independent_run_hoeffding_20261202_v1/README.md) 提供表格和数据流文字图。

合成 reader 回归 **7 passed**：权重不等时核对 `N_eff` 与半径、planned failure 记为 `−1`、拒绝缺失/abstained/重复 run/越界 score；随后 `python -m pytest -q tests/test_pion_*.py --tb=short` 全部 **395 passed**。它证明代码实现和代数算例，不证明真实 run 相互独立、目标支持 `M(t)` 已由 score-map 全域推导证明，也不提供 anchor/reference 共同偏差界。**后续可继续：**将此 reducer 接到真实 run-level source snapshot 需先冻结来源 manifest、每次运行独立性审阅与 seed/state/process 隔离 receipt；producer 必须交出所有计划块的完整状态而不能只交均值。再为 anchor interval 两端生成 worst-LCB 曲线，并分别验证共同随机数、跨运行共享 gauge state、复用自适应参数三种独立性负控。它只是一条可选的 score-chain dependence route，不替代 bounded block-risk estimand，也不会单独关掉 Pion gate。


### 2026-12-02 Pion 逐状态 anchor 的非线性桥与可审输入

- 【理论定义】沿用 [bounded block-risk 合同](bounded_block_risk_contract_v1.md) 的物理目标 $m_*=a_t m_{\pi,0}$、$R=2.9$、三个固定比较、效应门 $0.05$、$\alpha_{\rm score}=.04$ 和 $\alpha_A=.01$。逐状态 scalar route 沿用冻结的 $t=4$ 映射及失败语义，计划 score block 的明确失败编码为 $-1$。对 anchor 的缺失、非法输入或未解决的状态弃权，保留计划分母；原合同的目标律须由完整分析计划定义。对已含物理目标覆盖的完整集合 $A_*$，可用固定目标点的 joint-pass IUT 或整个预定域的同时端点带，两种输出的错误控制按各自合同执行。
- 【假设】对同一固定 anchor 状态及平稳律 $\pi$，令 $u=C_{\rm fold}(4)>0$、$v=(C_{\rm fold}(3)+C_{\rm fold}(5))/2$、$r=v/u$。逐状态映射 $g(r)=\operatorname{acosh}r$ 在已审支持 $r\in[r_L,r_U]$ 上有效，$r_L>1$，且 $E_\pi u>0$、$E_\pi v$ 有限。逐状态有效性和 ensemble-mean 周期 PP 谱的正性是两个独立前提。
- 【理论定义】用同一目标律的四个联合矩 $a=E_\pi u,\ b=E_\pi v,\ c=E_\pi r,\ d=E_\pi r^2$ 定义 $s=b/a$ 和 $m_{\rm agg}=g(s)$。由 $c-s=-\operatorname{Cov}_\pi(u,r)/a$ 与 $g''(x)=-x/(x^2-1)^{3/2}$，令 $h=g'(s)(c-s)$、$J=\frac{r_L(d-2sc+s^2)}{2(r_L^2-1)^{3/2}}$，则
  $$
  h-J \le E_\pi g(r)-m_{\rm agg}\le h .
  $$
  若同一 ensemble 的正谱识别给出 $m_{\rm agg}-m_{\rm PP}\in[0,S]$，且目标对齐收据给出 $|m_{\rm PP}-m_*|\le D_{\rm map}$，则共偏差区间为 $[h-J-D_{\rm map},\,h+S+D_{\rm map}]$。在四矩 joint confidence set 上向外包住这一整段，取两个端点绝对值的最大值作为 $C_U$，按原门检查 $C_U/R\le.01$。可用同一获准 anchor snapshot 联合估计这些矩；随机上界的失覆盖须与 anchor 均值区间等事件在同一个 $\alpha_A$ 账本内登记。若选择直接覆盖 $m_*$ 的版本化 setwise 路径，已纳入 $A_*$ 的桥项只记一次。
- 【由现有合成证据支持】同一个 $m_{\rm eff}(4)=0.50$ 可对应 $m_{\rm PP}=0.15$ 或 $0.45$，且两组正周期谱均在合同域内。即使逐状态变动、分母加权差和 Jensen 项均为零，谱项仍可超过 $0.029$。[正两态 alias 报告](anchor_scalar_nonidentifiability_20261128_v1/README.md)
- 【历史理论定义；CPU 方法缺口已由后续条目补齐】原计划要求同一 snapshot 的有序 `state_id, trajectory_id, block_id, u, v, r, r², scalar_status`，输出四矩同时区间、$h$、$J$、$S$、$D_{\rm map}$、$C_U$ 与完整分母，并检查常量 $r$、Jensen 项、分母权重交换、非正分母、坏支持和缺失状态。该轮当时只有内存算例；随后 2026-12-02 的 `anchor_nonlinear_bridge.py`、snapshot reader 与图文报告实现了联合区间、source-byte 检查及 invalid-state 分母保留，`tests/test_pion_anchor_nonlinear_bridge.py` 覆盖非正分母、support 绑定/舍入错误和 invalid anchor state。此处 CPU/synthetic 方法缺口已关闭；它不认证生产支持、$S/D_{\rm map}$ 来源、覆盖率或 `C_U/R` 物理门，这些仍按下一段和最新 source-receipt 合同验收。
- 【需生产验证】当前仍需获准的 `S16T16`、$\kappa=.14$ 候选盲 PP-even/A4P-odd E-reference 与原始 anchor/score bytes、同一 map 的支持或已证 tail receipt、$a>0$ 与四矩联合覆盖、正谱/overlap 或可审的 $S$ 和目标对齐 $D_{\rm map}$。score 与 anchor 的 Markov 路线分别需要各自的 `gamma_ps`、burn-in、适用于所选路线的初态或全路径 TV 收据和状态/块身份；独立完整 run 路线需要 run 级独立性、相应样本量与共同目标条件。scalar 条件推断的独立性或条件有效性收据、setwise 路线的整体覆盖、source-to-reader 派生与 reviewer/确认授权仍分别适用。物理门维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，封存数据关闭。


### 2026-12-02 四矩 anchor bridge reducer 与合成图文诊断

新增 [`anchor_nonlinear_bridge.py`](anchor_nonlinear_bridge.py)：从同一 anchor state 构造 $u=C_{\rm fold}(4)$、$v=[C_{\rm fold}(3)+C_{\rm fold}(5)]/2$、$r=v/u$、$r^2$，以既有 corrected Markov vector-box reducer 取得四项同时区间，再外包 $s=E[v]/E[u]$、分母权重项 $h$、Jensen 项 $J$，并加入输入的 spectral-bias 区间与目标对齐上界计算 $C_U/R$。snapshot reader 读取 immutable anchor snapshot，并要求 support receipt 同时绑定 map ID、split、chain、protocol hash、ordered state IDs hash、correlator hash 和四项固定顺序；缺 receipt、绑定不符、任何计划 state 无效或 `u/v` 支持不正时均保留分母并 abstain。严格 schema 和 source hash 绑定只校验 receipt 字节身份及字段一致，**不证明 receipt 的数学依据或独立审阅**。由样本极值缩小 $r$ 支持明确禁止；窄于原 map 域 $[\cosh(.1),\cosh(3)]$ 的支持必须由独立 receipt 覆盖全部计划 state。

合成报告见 [`anchor_nonlinear_bridge_20261202_v1/README.md`](anchor_nonlinear_bridge_20261202_v1/README.md) 与[偏差分解图](anchor_nonlinear_bridge_20261202_v1/bias_decomposition.png)。三种同 `r={1.2,2.0}` 的 toy 只改变正分母权重：equal denominator 的 $h\simeq0$；low-r-heavy 得 $h\simeq+0.2041$；交换权重后 high-r-heavy 得 $h\simeq-0.1336$。toy 假定较窄支持 `[1.2,2.0]`、`S=[0,.01]`、`D_map=.005`、`R=2.9`，三种总区间的最大 $C_U/R$ 分别约为 `.1151/.0756/.1896`，均未过 `.01` 门。该图具体显示即使 $h$ 可精算，粗谱曲率界也能主导 `C_U`；收紧它必须有全计划支持/谱收据，不能按观测结果回调。报告分母为 synthetic planned/valid/failed/abstained=`6/6/0/0`，物理 anchor=`0/0/0/0`、reference gate=`1/0/0/1`。artifact hash `11/11` 核对通过。

`tests/test_pion_anchor_nonlinear_bridge.py` **8 passed**；本 checkout 的 `python -m pytest -q tests/test_pion_*.py --tb=short` **403 passed in 8.16 s**，另有两模块 `py_compile` 和 `git diff --check` 通过。这些是实现与合成输入回归，不是 Markov coverage、source support、正谱偏差或 E-reference 证据。当前 float reducer 虽在选定运算处使用 `nextafter`，仍没有完整正确舍入/向外算术证明；output 均标 `certified=false`、`physical_score=null`。

**下一执行者：**先实现并独立验证完整 outward interval arithmetic，再定义/审阅 `u,v` 的非数据依赖有限支持或 tail receipt 与 `S,D_map` 的联合 alpha 账；随后用获准 open anchor snapshot 接入 source-bound receipt，并将所有 invalid/failed 状态及 score-anchor 跨链依赖报告到图表。缺任一项就保留 conditional-only 状态，不得用本图的 toy `S/D_map` 或人为窄化支持关闭 `C/R` gate。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 四矩 bridge 的 Decimal outward arithmetic 回归

将上一节 bridge 内部的选点 `nextafter` 传播替换为 [`anchor_nonlinear_bridge.py`](anchor_nonlinear_bridge.py) 中的 100-digit Decimal interval arithmetic：binary64 输入端点以 `Decimal.from_float` 精确保留；`+,-,×,/` 分别向 `ROUND_FLOOR/ROUND_CEILING` 传播；`sqrt` 利用 Decimal correctly-rounded nearest root 并扩到相邻 Decimal 值；回到 binary64 时与 `Decimal.from_float(result)` 精确比较，再按方向用 `nextafter` 调整。`r²` support receipt 现在必须 outward 包住 exact binary64 `r` 端点的平方，inward-rounded 下界会拒绝。bridge 输出标记 `certified=false`，因为这只证明**给定区间端点的代数传播**，不认证输入 Markov 四矩 box、support 声明或随机覆盖。

保留的同一组三个合成两态结果中，`C_U/R` 为 equal denominator `0.1151453`、low-r-heavy `0.0755601`、high-r-heavy `0.1895802`，仍都超过 `0.01`；target alignment `D` 单测验证总区间上下边各扩展 `D`，而不再相消。新增除法 `1/3`、`sqrt(2)`、Decimal→binary64 端点包含性以及 inward `r²` receipt 负控；定向 `tests/test_pion_anchor_nonlinear_bridge.py` **12 passed**，全套 `python -m pytest -q tests/test_pion_*.py --tb=short` **407 passed in 7.48 s**。图文报告更新为 [`anchor_nonlinear_bridge_20261202_v2/README.md`](anchor_nonlinear_bridge_20261202_v2/README.md)，artifact/source manifests 分别 `11/11`、`5/5` 核对匹配。

文字流程：`binary64 joint-box endpoints -> exact dyadic Decimal conversion -> directed algebraic interval operations + adjacent-value sqrt enclosure -> outward binary64 endpoints -> C_U/R conditional gate -> source/support/coverage still unauthenticated`。完整端到端 outward proof 尚未闭合：`markov_anchor_mean_box` 生成的输入区间与 Markov 半径仍需单独审计 directed rounding / overflow / subnormal 行为；`u,v` 全计划支持、`S/D_map` 的来源和共同 alpha 预算、anchor/score 独立性与真实 joint coverage 仍缺。下一执行者先将同样的数值审计应用到上游 Markov mean-box reducer及其 TV/失败分母变换，再提供 `u,v` 的解析全域范围或独立 tail receipt；之后才考虑合并统计覆盖事件和真实 snapshot。当前 Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 上游 Markov vector mean-box 的向外算术与分母审计

已将 `bounded_block_risk_anchor_vector.py` 的上游 reducer 改成有向区间计算，并在 [`anchor_vector_outward_20261202_v1/`](anchor_vector_outward_20261202_v1/) 留下可复跑的文本诊断、协议、结果、run receipt 与 SHA-256 清单。文本流程为：

```text
完整输入矩阵 -> binary64 canonicalization -> exact dyadic Fraction 均值/支持宽度/alpha-TV
 -> 120-digit directed Decimal log、Bernstein 代数与 sqrt 区间
 -> outward binary64 半径及 confidence-box 端点
 -> 单次 joint-path TV 扣减 -> d 维 Bonferroni -> joint mean box
 -> 仍需 certified fit-range map -> m_star / C bridge
```

对输入被规范化后的每个 binary64 值，`Fraction.from_float` 保留精确 dyadic 值；坐标均值、支持宽度和 `alpha_anchor - initial_law_tv_bound` 用精确有理数计算。Bernstein 的 `log(2d/alpha)`、平方根和其余代数式由 120 位 `Decimal` interval 向下/向上传播；与当前运行时 Python 3.13 对应的文档说明 `Decimal.ln()` 按 `ROUND_HALF_EVEN` 正确舍入、`sqrt()` 正确舍入，因此代码把最近值扩至相邻 Decimal 值，再做定向 binary64 转换。对外 `stationary_alpha_after_tv` 与 joint-coverage 下界均向下舍入；每坐标另给 mean interval 和 raw-radius outward interval。见 [Python 3.13 Decimal 文档：ln](https://docs.python.org/3.13/library/decimal.html#decimal.Decimal.ln) 与 [sqrt](https://docs.python.org/3.13/library/decimal.html#decimal.Decimal.sqrt)。

依赖处理：`TV` 是一条完整 anchor path 的联合 TV 预算，在 `alpha_anchor` 中只扣一次，随后 Bernstein tail 才按 `d=n_features` 做 Bonferroni；不会把 TV 误乘 `d`。成功结果必须含完整矩阵；任一 NaN、缺失、非有限或超出预先支持的元素使整个调用抛出 `ValueError`，不静默删行、不将缺失改码为失败。成功输出新增 `anchor_state_rows` planned/valid/failed/abstained 分母。这个内存 reducer 对失败调用不产生 box receipt；未来 snapshot adapter 仍必须从计划 ID 清单显式保留 missing/failed/invalid 状态并整体 abstain，不能先过滤再调用。

图文诊断使用 4,000 行确定性的 sine/cosine 数组而非 Markov chain 或物理测量；假设 `gamma_ps=.20`、`alpha_anchor=.01`、path-TV `.001`，展示三坐标 raw 半径约 `.232547, .465095, .232547` 及向外 confidence-box 端点。该表只展示公式的数值流，不是覆盖率检验。定向测试 **14 passed**，包括 exact-fraction 均值包含性、独立 240 位 Decimal 公式对 raw-radius outward interval 的复核、一次 TV 扣减、近耗尽 alpha、最小 subnormal support、binary64 半径 overflow fail-closed 与完整行拒绝；全 Pion suite **410 passed in 8.12 s**，两个相关模块 `py_compile` 通过。Artifact 清单 `4/4`、run receipt 清单 `3/3` 核对匹配。

本节关闭的是**在给定 binary64 数据、支持端点、gap 与 TV 假设下的计算舍入边界**。它不验证函数确实由同一个平稳 anchor chain 产生、不证明 `gamma_ps`/path-TV/feature support，也不证明实际 coverage；因此该 reducer 与诊断继续 `certified=false`、`physical_score=null`。

**下一执行者边界：**(1) 先为四矩桥所需的 `u=C_fold(4)`、`v=[C_fold(3)+C_fold(5)]/2` 及其比值确定全计划非数据依赖有限支持。可研究有限格点/Dirac 算符范数与统一最小奇异值能否给出解析界；若无 uniform inverse bound，则研究预先定义的截断加失败编码，或独立 tail receipt，禁止用观测样本极值收窄支持。(2) 冻结单一 `alpha_A=.01` 账本：若支持/tail、谱项 `S`、目标 map 项 `D_map` 使用随机收据，各自预留 `alpha_support, alpha_S, alpha_D`，连同 vector-box 覆盖概率预算的总和不得超过 `.01`；当前 reducer 传入的 `alpha_anchor` 不能既完整给 mean box 又重复用于这些收据。(3) 为获准的 open anchor snapshot 做 source-bound adapter：绑定有序全计划 state IDs、原始 correlator hashes、map/protocol/support contract；输出 planned/valid/failed/abstained 全分母，任何缺项整体 abstain。(4) 将 score 与 anchor 的 pseudo-gap/初态 TV 或独立完整-run 证明、正谱/overlap `S`、同一 $m_*$ 的 `D_map`、四矩联合区间与 `C_U/R≤.01` 放入同一 coverage/依赖图。上述任一项没有来源或联合错误率账本，就保留当前 `NOT_READY/UNCERTIFIED`，sealed inputs 继续关闭。

### 2026-12-03 Anchor t=4 比值支持：正谱与周期性不能推出冻结区间

为解决上一节的全计划 support 依赖，先检查冻结 map `m_eff=acosh(r_4)` 的支持能否只由 `T=16` 和正谱形式推导。对任意正振幅的单态周期相关函数

```text
C_f(t) = A [exp(-E t) + exp(-E (16-t))],  A>0, E>=0
```

有精确递推 `C_f(t-1)+C_f(t+1)=2 cosh(E) C_f(t)`，因此 `r_4=[C_f(3)+C_f(5)]/[2 C_f(4)]=cosh(E)`、`m_eff=E`。`E=0` 给 `r=1 < cosh(0.1)=1.005004...`；`E=4` 给 `r=27.3082 > cosh(3)=10.06766...`；$E$ 可继续增大，$r$ 无有限上界。故周期性、正振幅和正转移谱结构本身既不能推出下界 `m_eff>=0.1`，也不能推出上界 `m_eff<=3`。这是对“仅凭 positivity/T 可得该支持”的数学反例，不是关于真实 Wilson ensemble 能量谱的实测主张。

图文产物 [`anchor_support_theory_20261203_v2/`](anchor_support_theory_20261203_v2/) 给出 `r_4=cosh(E)` 曲线、冻结 `[0.1,3]` 的有效区域、两个越界反例及 source/artifact hashes。脚本 [`anchor_support_theory_diagnostic.py`](anchor_support_theory_diagnostic.py) 的回归 **12 passed**，逐项检查周期相关函数恒等式、低/高端越界、输入失败和报告哈希；全 Pion 专项 `python -m pytest -q tests/test_pion_*.py --tb=short` **422 passed in 7.87 s**，`py_compile` 和 `git diff --check` 通过。方法分母 `5/5/0/0` 只计图上五个解析能量点；物理 evidence 仍 `1/0/0/1`，没有读取 correlators、links、sealed split 或支持收据。

**本轮自选的 v1 接受规则：**继续把 `[0.1,3]` 当作锁定的 analysis domain，不称作由 `kappa=.14`、几何或观测样本推导出的全局支持；保留 `anchor_scalar_reader.py` 的 no-clipping、out-of-range 整体 abstain 语义。四矩路线的 source-bound receipt 必须用一个确定性、非数据自适应证明覆盖**所有计划 state** 的 `u=C_fold(4)>0`、`v=[C_fold(3)+C_fold(5)]/2>0`、`r=v/u∈[cosh(0.1),cosh(3)]` 及 `$r^2$` 外包；任何计划行无效或越界都整体弃权并保留计划分母，不能删异常 state 后再估支持。`alpha_A=.01` 全额用于 mean-box 的随机覆盖；`r` 支持、spectral-bias `S`、target-alignment `D_map` 在本合同版本只接受确定性全域界。若只能通过统计收据给出其中任一项，必须先创建版本化 alpha ledger 并重新做 simultaneous coverage 预算，不能复用同一个 `.01`。缺确定性支持证明时当前实现正确返回 `ABSTAIN_SUPPORT_RECEIPT`，Pion 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

文字流程：`T=16 positive single-state counterexample -> frozen r interval not implied -> retain protocol domain, never sample-clip -> prove deterministic full-plan support + S/D_map or ABSTAIN -> preserve planned denominator and alpha_A ledger`。

## 2026-12-03 Robust reference-family score diagnostic

### Current status

The v1 score is a conditional diagnostic under one selected periodic-cosh reference mass. For candidate kernel `K`, it reports

```text
R_v1(K | m0) = mean_t Var_boot[q_K(t; m0)] + mean_t (qbar_K(t; m0) - 1)^2
q_K(t; m0) = C_K(t) / (A_K(m0) f_PP(t; m0))
score_v1 = 100 * R_v1(local | m0) / R_v1(K | m0)
```

The current pilot's reference gates failed, so every official `score` remains `null`. Do not use the robust-score work below to bypass that gate or to rescore the already inspected validation split. Keep the frozen v1 estimator and archived results unchanged; any alternative must have a new name/schema and remain diagnostic until its coverage and physical reference are accepted.

Evidence already in [`doc/pion_ranking_stability.md`](../../doc/pion_ranking_stability.md): on RTX 3060, the tuned-Gaussian / signed-mixture risk ratio is `0.471` on reference window `4–8`, `7.026` on `5–8`, and `3.703` on `6–8`; the point ranking reverses as the reference window changes. A synthetic signed two-excited-state example reduces v1 loss from `0.05996` to `0.03159` while increasing noiseless early-energy bias from `0.08074` to `0.13552`. These are method sensitivity findings, not calibrated probabilities or new ensemble evidence.

### Candidate robust estimand: score set over a jointly covered reference family

Do not select one favorable reference window after looking at the candidate ranking. Define, before evaluation, a candidate-blind joint confidence family `F0` of admissible reference shapes. It must carry the correlations among times and include the normalization used by the exporter. A mass interval alone is insufficient when the single-cosh spectral form is in doubt; represent remaining model discrepancy as a joint shape set, for example `f0(t) ∈ [fL(t), fU(t)]` with a coverage/lineage receipt over all scored times.

For every common `f ∈ F0`, fit each candidate's amplitude using the same frozen late-time rule, then compute the existing `R_v1(K | f)` on paired validation blocks. The diagnostic score becomes set-valued:

```text
S_K(f) = 100 * R_v1(local | f) / R_v1(K | f)
S_K^robust = [ inf_(f in F0) S_K(f), sup_(f in F0) S_K(f) ]
```

All candidates must use the same `f` in each paired draw. Do not let each candidate choose its own best mass/window, do not divide by an arbitrary epsilon to hide a zero-risk denominator, and do not replace a zero/near-zero candidate-risk lower bound with a finite upper score. If the candidate denominator can include zero, the ratio upper bound is `+∞` or the score is `ABSTAIN`. A ranking is robust only when the entire calibrated score interval lies on one side of `100`; an interval crossing `100` is inconclusive. This preserves the v1 loss definition while exposing reference-set sensitivity, but it does not itself fix omitted-state bias.

As a separate secondary estimand, investigate bounded per-block loss

```text
L_b(K; f) = mean_(t in {2,3,4,5}) min((q_b,K(t; f) - 1)^2, 1)
```

and simultaneous paired bounds for `E[L(local; f) - L(K; f)]` uniformly over `F0`. This is a new bounded-risk estimand, not v1 risk or a drop-in replacement. Predeclare whether this contrast or the set-valued v1 score is primary before any new scored data; allocate one familywise error budget across reference coverage, candidate comparisons and any shape/box search. For dependent Markov chains, use an independently reviewed block-dependence or Markov/TV receipt; an ordinary bootstrap over short correlated blocks is not a coverage proof.

### Required CPU-only method study

1. Reproduce the published v1 window-rank reversal from the archived summary without loading gauge or propagator bytes. Mark these windows as sensitivity points, not a confidence set.
2. Implement a separate `robust_score.py` (or diagnostic-only module) with exact/shared-reference finite-family evaluation first. Reject missing windows, incomplete time coverage, nonpositive/invalid amplitudes, nonfinite or zero-risk denominators, duplicate candidate IDs, unpaired block IDs, and non-closed planned denominators. Do not modify `statistics.risk()` or the v1 result schema.
3. Add small known-spectrum controls where the true reference shape is inside `F0`, at its boundary, and outside it. Include positive and signed excited contributions, cancellation at one selected time, a near-zero ground overlap, and two candidates whose point ranking reverses across `F0`. The simultaneous score set must contain the oracle score when coverage conditions hold; a set crossing `100` must not emit a winner.
4. Verify scale invariance under a common nonzero real rescaling of a kernel, paired covariance preservation under shared resamples, zero denominator handling, and monotone widening when `F0` expands. Failure, invalid amplitude, or missing shape boxes stay in `planned/failed/abstained`; never discard a bad bootstrap replica to narrow the set.
5. Only after the finite-family reader is sound, study a continuous mass/shape family with outward interval bounds or a proved subdivision remainder. A grid over mass is exploratory and cannot certify the supremum. Add missed-interval and subdivision-budget negative controls; every unresolved sub-box remains in the reported union.

Every report needs a figure with the candidate score envelope against the `100` equality line, the reference family/window span, and a paired block-flow diagram; also write a text explanation of the loss, coverage assumptions and failure rules. Include protocol/source/artifact hashes and separate denominators for shape boxes, paired blocks, score replicas and reference calibration.

### 2026-12-03 CPU prototype completed: finite-reference score envelope

Implemented [`robust_score.py`](robust_score.py), synthetic runner [`robust_score_diagnostic.py`](robust_score_diagnostic.py), and [`../../tests/test_pion_robust_score.py`](../../tests/test_pion_robust_score.py). The new helper is separate from the v1 evaluator. Given same-shaped paired risk draws over ordered reference IDs, it forms `risk(local)/risk(candidate)` for each reference and comparator, applies a two-sided percentile interval to every cell with Bonferroni `alpha_score/(n_reference*n_comparator)`, and reports the outer union `[min lower, max upper]`. A zero candidate-risk draw makes the ratio upper bound unbounded and returns `ABSTAIN`; it is not hidden with `score_epsilon`. Invalid axes, duplicate reference/candidate IDs, nonfinite/negative risks or alpha allocations above the total budget also fail closed. Every result has `certified=false` and `physical_score=null` because this helper cannot authenticate shape coverage, data lineage or paired-resample provenance.

The figure and reproducible arrays summary are in [`robust_score_finite_reference_cpu_20261203_v1/`](robust_score_finite_reference_cpu_20261203_v1/). This controlled synthetic example fixes three reference IDs and the same 2,048 paired lognormal risk draws for both arms. Candidate/baseline median ratios are `0.500` (early), `2.000` (nominal), and `1.298` (late); the cellwise simultaneous intervals are `[0.480,0.522]`, `[1.925,2.086]`, and `[1.249,1.357]`. The union envelope is `[0.480,2.086]`, crossing equality at `1`, so the routine reports `DIAGNOSTIC_ENVELOPE_CROSSES_EQUALITY` instead of a winner. The alpha ledger assigns `0.01` to a future independent reference-family coverage event and `0.04` to risk intervals; with three finite family cells this prototype uses `0.01333` per two-sided cell. These synthetic reference points have no coverage receipt, so this ledger is bookkeeping, not a calibrated 5% claim. Shape-box and score-cell denominators are each `3/3/0/0`.

The plot shows all three paired intervals and the ratio-1 line; the text flow is `finite reference IDs -> shared paired risk draws -> Bonferroni intervals per reference/comparator -> union envelope -> crosses 1 -> inconclusive`. Focused regression: **5 passed**. It covers ranking reversal, scale/reference-order invariance, zero denominator abstention, invalid alpha/IDs, the chart and source/artifact hashes. No ensemble data, PP/A4P files, cached propagators or held-out split were opened; v1 remains unchanged and official score remains null.

**Next:** the current helper assumes a finite family was already covered and uses percentile intervals only to demonstrate simultaneous bookkeeping. Implement a same-snapshot reader for an independently produced joint PP/A4P reference-shape confidence set with full time correlation, discrepancy bounds, source hashes and reviewer/coverage receipt. Then add exact outward evaluation of `q(t;f)` and the amplitude refit over each shape box, or a proved subdivision bound for a continuous set. Calibrate the complete pipeline on independent known-spectrum nulls with signed/positive excited states, low overlap and block dependence; preserve every planned fit/draw failure. Do not connect this prototype to `evaluate()` or use its synthetic intervals to release scores.

### Evidence and execution boundary

Use only synthetic known-spectrum inputs and archived summary data for this CPU study. Do not rerun QUDA, reopen the Pion validation set, read any sealed/confirmation split, or overwrite `results/`. Real scoring requires a new candidate-blind reference package with raw PP/A4P bytes, source/operator conventions, joint mass/shape coverage, dependence calibration, provenance, and independent statistical/physics review. Until those gates pass, retain v1 `score=null`, label every new score `diagnostic_only`, and keep the task `NOT_READY/UNCERTIFIED`.

### 2026-12-03 source-bound finite-family reader contract

Implemented [`robust_score_reader.py`](robust_score_reader.py) as a separate immutable-snapshot input gate for the diagnostic estimator. The snapshot must contain exactly six files: ordered joint reference-family JSON, coverage receipt, review receipt, opaque PP bytes, opaque A4P bytes, and paired-risk-draw NPZ. The family declares all eight axes `PP_t2..t5, A4P_t2..t5`; every PP interval must be finite and strictly positive, each box keeps one shared shape ID across all axes, and candidate/reference/block IDs must be unique and ordered. The paired draw array has exact axes `(reference shape, paired block, candidate)`. Coverage/review records must bind exact source hashes and claim candidate blindness, joint all-axis coverage, reference/score independence, a lower coverage bound meeting the explicit alpha allocation, and review of conventions, discrepancy, pairing and failure denominator. This is a **schema/byte-binding prototype**, not an evaluator: it does not parse/recompute the opaque PP/A4P payload or risk draws, authenticate expected hashes/reviewer identity, prove the coverage theorem, or establish block independence. Therefore even a structurally accepted input returns `certified=false`, `physical_score=null`; malformed or under-covered input abstains with any already declared shape/block planned counts retained.

The updated figure and protocol are in [`robust_score_finite_reference_cpu_20261203_v3/README.md`](robust_score_finite_reference_cpu_20261203_v3/README.md) and [`reference_ratio_envelope.png`](robust_score_finite_reference_cpu_20261203_v3/reference_ratio_envelope.png). **Figure description:** left panel plots score `100×R(local)/R(candidate)` at three reference sensitivity points with simultaneous intervals and a horizontal 100 line; the full envelope is `[48.0,208.6]`, so the reference-dependent ranking is inconclusive. Right panel shows `joint PP/A4P boxes -> common ordered block IDs -> risks by shape/block/arm -> simultaneous intervals -> union score set`, with a note that byte hashes do not authenticate coverage or review claims. Text flow and exact alpha ledger are in the README/protocol. Denominators: shape points `3/3/0/0`; paired synthetic draws `2048/2048/0/0`; score replicas `6144/6144/0/0`; independent reference-calibration panels `0/0/0/0`. The first three denominators are method fixtures, not data coverage. Focused reducer + snapshot-reader tests: **11 passed**; no physical PP/A4P data or validation/sealed split was read.

**Still open:** the finite-grid known-spectrum mass controls below are now implemented, but they do not span a joint PP/A4P reference-shape set. Remaining work is (i) recompute amplitude and `q(t;f)` from a trusted captured PP/A4P/candidate snapshot with all fit failures retained, instead of accepting externally supplied risk draws; (ii) calibrate the v1 ratio-score pipeline under the actual dependent-block law; (iii) outwardly bound continuous joint shape-box ratios, including missed-interval and budget-stop subboxes; and (iv) obtain trusted source, joint-coverage, reviewer, lineage and independent-block receipts. The Markov study below advances only the separate bounded-risk estimand under a known synthetic law. Until production gates pass, the new reader and score remain diagnostic-only and v1 stays unchanged.

### 2026-12-03 Known-spectrum finite-family score controls

Added [`robust_score_known_spectrum_diagnostic.py`](robust_score_known_spectrum_diagnostic.py), its regression [`../../tests/test_pion_robust_score_known_spectrum.py`](../../tests/test_pion_robust_score_known_spectrum.py), and report [`robust_score_known_spectrum_cpu_20261203_v1/`](robust_score_known_spectrum_cpu_20261203_v1/). The controlled model is `C(t)=A0 f(m0,t)+A1 f(m1,t)`, `f(m,t)=exp(-mt)+exp(-m(16-t))`; each candidate's generated blocks are evaluated with the existing `statistics.risk()` using amplitude times `5..8`, score times `1..4`, 32 blocks, 32 resampling rows, and a shared reference-mass grid `{0.30,0.35,0.45,0.50,0.55,0.60}`. The declared synthetic `F0` domain is `[0.30,0.60]` and is only a finite sensitivity grid, not a continuous confidence set.

![Known-spectrum finite-reference score stress tests](robust_score_known_spectrum_cpu_20261203_v1/known_spectrum_reference_scores.png)

The figure's four panels plot `100×risk(local)/risk(candidate)` with the 100 equality line, the known ground mass, and the synthetic `F0` span. The in-family positive-excited case has envelope `[85.05,115.44]` and crosses equality; the boundary case has `[0.99,112.57]` and also crosses; the out-of-family `m0=0.70` case is `[90.32,95.72]` and favors baseline only in this synthetic fixture. The fourth panel uses signed candidate overlap `A1/A0=-2.74059669`, chosen so its noiseless correlator cancels at `t=2` (`C(2)=5.6e-17`); its envelope `[2.50,33.04]` lies below equality. A near-zero ground-overlap negative control is rejected by the production amplitude-z gate (`z=2.113 < 5`), with planned/valid/failed/abstained=`1/0/1/0`.

The 128 panels are independently generated Gaussian block-noise replicas, shared across all references and both arms. They are used only to stress the reducer's paired-axis and envelope plumbing; the percentile intervals are not calibrated dependent-block confidence intervals. Denominators: oracle scenarios `4/4/0/0`; reference cells `24/24/0/0`; panel score replicas `3072/3072/0/0`; separate near-zero-overlap failure `1/0/1/0`. Focused test: **1 passed**; full `python -m pytest -q tests/test_pion_*.py --tb=short`: **434 passed in 9.79 s**. Source and artifact hashes are checked by the focused test. No PP/A4P bytes, validation data, or sealed inputs were read, and no production score or v1 behavior changed.

### 2026-12-03 bounded block-risk: known two-state Markov calibration

Implemented [`robust_score_markov.py`](robust_score_markov.py), its reproducible runner [`robust_score_markov_diagnostic.py`](robust_score_markov_diagnostic.py), regression [`../../tests/test_pion_robust_score_markov.py`](../../tests/test_pion_robust_score_markov.py), and report [`robust_score_markov_20261203_v1/`](robust_score_markov_20261203_v1/). This is the separately named secondary estimand `E[L_local-L_candidate]` with per-block losses in `[0,1]`; it does not replace the v1 variance-plus-bias risk or the v1 ratio score. The toy maps `X_t∈{-1,+1}` to `L_local=(1+X_t)/2` and `L_candidate=(1-X_t)/2`, so the target contrast is the stationary mean `theta=E[X_t]`.

Under the known stationary transition law `P(-→+)=(1-rho)(1+theta)/2`, `P(+→-)=(1-rho)(1-theta)/2`, a finite-state dynamic program computes the count distribution for 64 Markov-dependent blocks. Inverting inclusive equal-tail tests gives intervals; three predeclared risk cells use `alpha_risk/3=0.013333…` each. At true `rho=(0,0.5,0.9)` and `theta=(-0.20,0,0.15)`, exact-law marginal coverages are `[0.98976, 0.99105, 1.00000]`. If the same data are incorrectly analyzed as iid, coverage is `[0.98976, 0.87324, 0.42526]`. The high-persistence matched interval's weighted median width is `1.7822` on the bounded `[-1,1]` contrast scale; the iid-assumed width is `0.5806`. These results show the cost of dependence correction and why the toy is conservative when `rho=0.9`.

Independent holdout panels were generated only after fixing the interval rule and alpha allocation: 10,000 panels per cell, each containing 64 dependent states; holdout coverages matched the exact law within their 95% Wilson intervals. Planned/valid/failed/abstained are `3/3/0/0` risk cells, `30,000/30,000/0/0` independent holdout panels, and `1,920,000/1,920,000/0/0` within-panel states. The figure compares exact-law coverage with the misspecified iid result, plots interval widths, and diagrams the frozen calibration/holdout flow. The `0.01` reference-family budget remains reserved because the toy reference family is fixed by construction; conditional Bonferroni coverage under the matched law is at least `0.96`. The MC holdout validates the frozen toy procedure but does not authenticate any physical dependence law.

Regression: `python -m pytest -q tests/test_pion_*.py --tb=short` **447 passed in 10.97 s**. Source and artifact hashes are recorded in the report; no raw correlator, PP/A4P, gauge, propagator, validation or sealed bytes were read. **Boundary:** `rho` is known, the losses are binary and the arithmetic is float64 without outward rounding. This does not calibrate v1's nonlinear amplitude/`q` risk, estimate or bound the actual trajectory persistence, prove independent blocks, or provide physical coverage.

**Next:** first encode the candidate `q(t;f)`/amplitude pipeline into block-level bounded losses from an open, immutable PP/A4P snapshot while retaining every failed fit in its denominator; do not reuse risk draws supplied by an external producer. Then compare this secondary estimand and v1 score on independent calibration/score splits under an independently justified dependence bound (or a frozen finite-state model family), including rho-misspecification and signed/near-zero-overlap controls. For continuous joint reference-shape boxes, use outward interval bounds or subdivision with every unresolved child retained. Until source interpretation, joint coverage, dependence and reviewer receipts are real and bound to bytes, keep `physical_score=null`, task `NOT_READY/UNCERTIFIED`, and sealed inputs closed.


### 2026-12-03 bounded block-risk: 冻结有限 rho-family 的 robust interval

在已知 rho 的 exact two-state Markov 校准之后，新增 finite-family method robust_score_markov.py 中的 markov_mean_interval_over_rho_family / exact_family_coverage / holdout_family_coverage，runner robust_score_markov_family_diagnostic.py，测试 tests/test_pion_robust_score_markov.py 和报告 robust_score_markov_family_20261203_v1/。冻结集合为 rho ∈ {0, 0.5, 0.9}，仍是次级 estimand E[L_local-L_candidate]，没有修改 v1 evaluator 或 score。

对每个观测的 +1 状态计数 K，在集合内每个 rho 下反演同 alpha 的 exact-law equal-tail interval，输出这些区间的 hull。若真实 rho 属于预声明有限集合，hull 必包含真实 rho 那一条区间，因此其覆盖至少是已知真 rho 方法的覆盖，无需再将 alpha 除以 rho 候选数；每个三项 risk cell 仍分配 alpha_risk/3=0.0133333，reference-family 预留 0.01 不变。该证明只适用于有限集合成员，不能推出任意连续 rho ∈ [0,0.9] 的 coverage。

图中左栏给 exact family-hull coverage、iid 错设覆盖及独立 holdout 的 Wilson 95% 区间；中栏显示 family hull 的宽度代价；右栏说明“真 rho 属于冻结集合”是定理适用条件，并标出 rho=0.7 集合外案例只有 descriptive coverage、guaranteed lower bound=null。三条 family-member chain 的 exact coverage 均为 1.00000，nominal lower bound 为 0.98667；错用 iid interval 时分别为 0.98976、0.87324、0.42526。family 加权中位宽分别 1.8513、1.8570、1.7822；iid 宽度分别 0.6206、0.6238、0.5806。集合外 rho=0.7、theta=0 的 exact-law observed coverage 也是 1.0，但代码刻意不给 coverage guarantee。独立 holdout 为每个 family-member cell 10,000 panels、每 panel 64 states；总分母 risk cells 3/3/0/0、rho models 3/3/0/0、holdout panels 30000/30000/0/0、panel states 1920000/1920000/0/0、off-family sensitivity 1/1/0/0。全是 synthetic model evidence，不是物理链依赖校准。

图文和协议的 source hashes 3/3、artifact hashes 4/4 复核一致。定向 Markov 测试 25 passed，py_compile 和 git diff --check 通过。所有输出仍 physical_score=null。

![Pion bounded block-risk finite-rho-family coverage and width](robust_score_markov_family_20261203_v1/finite_rho_family_coverage.png)

**后续执行要求：**若继续采用有限-family合同，需由独立 dependence receipt 预先证明/约定实际 Markov persistence 只能属于该有限集合，并对 rho 候选集合选取方式做候选盲审阅；不能从数据挑出“最有利 rho”后仍声称上述覆盖。若物理链允许连续 rho，则转做连续范围的解析包络或带证明的网格余项，不得把 off-grid 0.7 的观察覆盖当成保证。下一步仍应从 open immutable PP/A4P snapshot 重算每块 q(t;f)/amplitude bounded loss，保留全部拟合失败，并联合检验 rho family misspecification、signed/near-zero overlap 和独立 calibration/score split。该有限-family toy 不校准 v1 非线性风险、独立 block、真实 dependence 或 PP/A4P joint coverage；生产 gate 保持 NOT_READY/UNCERTIFIED，sealed inputs closed。

### 2026-12-03 连续 rho：TV 网格余项与规模弃权

为补足有限 `{0,0.5,0.9}` family 对 off-grid `rho` 无覆盖保证的问题，新增 `robust_score_markov.py` 中的 `markov_mean_interval_over_continuous_rho_tv_grid`、runner `continuous_rho_tv_grid_diagnostic.py`、回归 `tests/test_pion_continuous_rho_tv_grid.py` 与图文报告 `continuous_rho_tv_grid_20261203_v1/`。这是同一 bounded block-risk 次级 estimand 的 model-theory extension，没有改 v1 score 或封存数据。

两链从同一 stationary 初态出发时，固定 `theta` 下每行转移的 TV 距离满足 `TV(P_{theta,rho},P_{theta,rho_j}) <= c |rho-rho_j|`，`c=(1+|theta|)/2`。若真 `rho` 位于事前声明的闭区间，网格最大最近点距离为 `h`，顺序 maximal coupling 给长度 `n` 路径界 `d=1-(1-c h)^(n-1)`。每个 rho knot 上把等尾检验的总水平降为 `alpha_grid=alpha-d`，再取 knot 区间 hull；最近 knot 的区间失败率至多 `alpha_grid+d=alpha`，故 hull 在连续 rho 区间内有条件覆盖。函数按 `|theta|<=theta_abs_bound` 取统一 `c`；rho 越界、模型错设或 theta 超出该界不在定理内。当前端点反演为 float64、未向外舍入，返回状态标为 conditional，不是 certified reader。

合成 off-grid 例子用 `n=8, theta=.2, rho=.37, alpha=.10`、`rho∈[0,.9]`，63 个 knot 的路径 TV 预算为 `.0497135`，每 knot 剩余 `alpha_grid=.0502865`。离格真实 rho 下精确 count-law coverage 为 `1.0000`，真 rho 已知的比较区间 coverage 为 `.9856`；加权中位区间宽由 `1.3898` 增至 `1.9024`。这些是一个小样本模型 fixture，不表示实际链校准。

![连续 rho 的 TV 校正覆盖、区间宽度和网格规模](continuous_rho_tv_grid_20261203_v1/continuous_rho_tv_tradeoff.png)

右图采用 Pion 每 cell `alpha=.04/3`、把一半 alpha 留给 TV 余项及最多 512 knots：`n=8` 需 473 knots 可运行；`n=16/64/128` 分别需 `1,011/4,240/8,546` knots，reader 对超限配置返回全域 `[-1,1]` 并 `ABSTAIN_GRID_BUDGET`。文字流为 `冻结连续 rho 区间 -> TV 距离决定 knot 间距 -> alpha 扣除路径 TV -> hull -> 网格预算不足时全域弃权`。

**已推进的连续-rho supremum 边界（2026-12-03）：**新增 [`markov_rho_bernstein.py`](markov_rho_bernstein.py)、runner [`markov_rho_bernstein_diagnostic.py`](markov_rho_bernstein_diagnostic.py)、回归 [`../../tests/test_pion_markov_rho_bernstein.py`](../../tests/test_pion_markov_rho_bernstein.py) 和图文报告 [`markov_rho_bernstein_20261203_v1/`](markov_rho_bernstein_20261203_v1/)。固定 `theta` 时，计数尾概率是 `rho` 的至多 `n-1` 次多项式；转移递推在映射区间上使用 exact `Fraction` Bernstein 系数，de Casteljau 将区间精确二分。每个叶区间的系数最小/最大值夹住多项式，叶区间 midpoint 的最大精确值给全局 supremum 下界，所有叶系数最大值给上界。最后转换为 float 时向外舍入，并把全部未决叶区间的 `rho` 端点和单元上界写入结果；预算耗尽仍返回有效外界并标 `ABSTAIN_SUBDIVISION_BUDGET`。

固定合成参数 `theta=1/5`、`rho∈[0,9/10]`、上尾阈值 `ceil(n/2)`，`n=8/16/32/64` 四格都在 `1/10000` 误差宽度和 256 次 subdivision 预算内收敛。`n=64` 的 supremum 外界为 `[0.959694900256013, 0.9597619290091213]`，宽 `6.70×10^-5`，进行了 10 次 subdivision、保留 11 个叶区间，CPU 诊断用时约 2.31 s。图中的 201 点 rho 扫描仅是描述性 sanity check；它与 certified bounds 相合，但不承担连续区间证明。测试将 `n=6` 递推与独立的 `2^n` 条路径有理数枚举逐点对照，另测 de Casteljau 映射、向外舍入、全叶区间覆盖和 subdivision-budget abstention；定向测试 **8 passed**。源文件和图文 artifact hashes 在报告目录可复核。

![Exact Bernstein continuous-rho supremum and dense-grid cross-check](markov_rho_bernstein_20261203_v1/continuous_rho_supremum_bounds.png)

**连续-rho 双侧区间反演已完成 CPU 方法边界（2026-12-03）：**新增 [markov_rho_bernstein_interval.py](markov_rho_bernstein_interval.py)、runner [markov_rho_bernstein_interval_diagnostic.py](markov_rho_bernstein_interval_diagnostic.py)、回归 [test_pion_markov_rho_bernstein_interval.py](../../tests/test_pion_markov_rho_bernstein_interval.py) 和图文报告 [continuous_rho_bernstein_interval_20261203_v1](continuous_rho_bernstein_interval_20261203_v1/)。每个候选 theta 都分别对包含观测 K 的上尾/下尾在整段 rho 上求 supremum；按上尾给下端、下尾给上端做有理数二分，Bernstein branch-and-bound 直接围绕 alpha/2 细分同一 heap 到符号可判或预算用尽。初始下界包括闭区间两端点及中点；每次细分再计入新 split 点和子格中点，避免真实最大值恰在端点时永远不能认证相等。根 bracket 的保守侧转换 float 时向外舍入；符号或 theta 预算不能确定时返回 [-1,1] 和显式 ABSTAIN_*。

条件论证限定为平稳 refresh 两态模型 P(y|x)=rho*1(x=y)+(1-rho)*pi_theta 且真 rho 落在预先声明区间。用相同 refresh mask 和 uniform coupling，K 关于 theta 单调；固定 rho 的上尾递增、下尾递减，取同一个 rho 区间的 supremum 保持方向。真 rho 下尾概率不超过 nuisance supremum，因此双侧 inclusive exact tests 的总排除概率不超过 alpha。**覆盖保证只针对包含 ABSTAIN -> [-1,1] 的完整程序；按求根成功筛选的样本不保证覆盖。**

图文报告精确枚举 n=6,8,12、theta∈{-1/2,0,1/2}、真 rho∈{0,9/20,9/10}，每个组合完整遍历 K=0..n；27 个 exact-law cell 均覆盖率 1.0000（名义 .80），但区间中位宽约 1.59–1.72，显示小样本 nuisance-supremum 的保守性。图右侧另给预算筛选负控：n=2, theta=-63/64, rho=1/4, alpha=127/2048 且仅 6 次 theta 迭代时，完整程序覆盖 32387/32768，两端弃权返回全域；成功样本概率质量为 381/32768，成功子样本覆盖为 0。这说明不得只报告 solver-success 子集。诊断图、精确分数、各 K root brackets、状态分母和 source/artifact hashes 均保存在报告目录；相关定向回归 14 passed，含端点 alpha/2 相等、单一 subdivision 预算、theta 预算弃权、nextafter 两侧外舍入及极大有理输入 fail-closed。

实现边界：输入精确有理标量的 numerator/denominator bit length 超过 12,000 时明确拒绝，避免 Python 十进制整数序列化失败；内部精确 telemetry 超限会 ABSTAIN_EXACT_TELEMETRY_LIMIT。这不影响已验证小样本，但并未替代 n=64 全部 K 的时间/峰值内存测量。

**仍待生产依赖证据：**从用户授权可读的 open immutable PP/A4P snapshot 按原始拟合失败口径重算 block-level q(t;f)/amplitude 与失败分母；由独立 receipt 给出平稳性/refresh-Markov 或路径-TV 依赖界及覆盖率，固定 calibration/score split、候选盲 alpha 账本和多比较合同；然后再将经过验证的真实 bounded block-risk 与参考族覆盖写入结果。先完成 n=64 全 K 的 CPU 时间/内存/弃权 profile，并与 TV-grid method 的精度和区间宽度比较，评估是否需要 polynomial-degree 降阶、递推缓存或分段 rho 范围。眼下全部只是 synthetic model-theory evidence，不认证真实链、依赖范围或 v1 非线性分数；保持 NOT_READY/UNCERTIFIED、physical_score=null、sealed data closed。

![连续-rho 区间覆盖、宽度和求解器筛选负控](continuous_rho_bernstein_interval_20261203_v1/continuous_rho_interval_coverage.png)

### 2026-12-03 理论复核与 n=64 连续-rho 资源边界

**随机 anchor set 的 IUT 适用条件。** 对事前固定的物理目标 $m_*$，若 $P(m_*\in A_*)\ge1-\alpha_A$，且对每个固定 $(j,m_*)$ 零假设，pointwise IUT 在完整联合抽样律下有边际 size $\le\alpha_S$，错误放行事件包含在 anchor miss 与 pointwise 误拒的并集中，故 $P(\text{false release})\le\alpha_A+\alpha_S$。因此 $A_*$ 与 score path 共享随机性本身不破坏**无条件**事件并集界；若只有给定 anchor 数据/覆盖事件后的条件 size，则仍需条件有效性证明或相应独立性 receipt。完整 $A_*$ 越出分析域就整体弃权；surrogate-to-physical bridge 只在总 $C/R$ ledger 记一次。IUT 仍只给 joint pass/abstain，不替代全域同时带。

**Bernstein 递推的 n=64 资源诊断。** 将 `count_tail_bernstein_coefficients` 改为 exact refresh-mask DP：第 $i$ 个 degree-63 Bernstein coefficient 对应恰有 `63-i` 个刷新边的 mask 条件 count law；一次递推同时构造 `K=0..64` 的全部系数，然后用 exact de Casteljau 限制到冻结 `rho∈[0,0.9]`。`tests/test_pion_markov_rho_bernstein.py` 与区间回归聚焦集合 **14 passed**；随后 `python -m pytest -q tests/test_pion_*.py --tb=short` 全套 **476 passed in 22.03 s**。独立有理路径枚举的现有测试保持通过。未插桩的 n=64 全 count-table DP 用时约 `0.751 s`，65 个计数、每个 degree 63，全部 Bernstein 质量系数逐阶和恰为 1。

图文报告 [`continuous_rho_bernstein_resource_20261203_v3/`](continuous_rho_bernstein_resource_20261203_v3/README.md) 的可复现 profile 开启 `tracemalloc`，故 all-K pass 计为 `5.332 s` / `2.47 MB` Python peak；进程 `ru_maxrss=111,198,208` bytes（macOS 口径，含 Python/Matplotlib imports）。同一 $n=64,\alpha=.04/3$ 下，仅 `K=32` 完整区间反演用 `14.853 s`，返回 `[-.9375,.9375]`、宽 `1.875`，20 次 tail-bound 调用且该配置未触发 rho 细分；这仍只是该一格的 conditional interval。TV-grid 路线要求 4,240 knots，超过 512 cap，返回全域 `[-1,1]` 并 `ABSTAIN_GRID_BUDGET`。图左给全部 65 个 K 的 no-split tail-supremum hull widths，图中比较 all-K coefficient pass 与单个 K inversion，图右比较中央格的区间宽度。CSV 使用 LF 行尾，runner 与报告 source hash 对应。

**边界和下一步。** 上述初始 profile 当时只反演 `K=32`；全 K 的 exact interval inversion 后续已由下一节完成，不能把旧 profile 的 `65/65` tail-polynomial 系数误写成当时的 65 个区间。当前连续-rho supremum、双侧区间、资源和全 K 图文报告分别见 [`markov_rho_bernstein_20261203_v3/`](markov_rho_bernstein_20261203_v3/README.md)、[`continuous_rho_bernstein_interval_20261203_v3/`](continuous_rho_bernstein_interval_20261203_v3/README.md)、[`continuous_rho_bernstein_resource_20261203_v3/`](continuous_rho_bernstein_resource_20261203_v3/README.md) 和 [`continuous_rho_bernstein_all_k_20261203_v1/`](continuous_rho_bernstein_all_k_20261203_v1/README.md)。下一步应在获准 PP/A4P snapshot 上重算 bounded block-loss，建立独立链依赖、anchor/reference joint coverage、候选盲 alpha ledger 和 source-bound 失败分母；不能把 synthetic refresh 模型的全 K 计算当成实际链的依赖收据。物理 Pion 门仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-03 连续-rho n=64 全 K 根反演：精确符号对称降本

新增 [`markov_rho_bernstein_all_k_diagnostic.py`](markov_rho_bernstein_all_k_diagnostic.py)、符号对称回归及报告 [`continuous_rho_bernstein_all_k_20261203_v1/`](continuous_rho_bernstein_all_k_20261203_v1/)。对 stationary refresh chain 有精确关系

```text
P_{−theta,rho}(K=k) = P_{theta,rho}(K=n−k)
C_(n−k) = [−upper(C_k), −lower(C_k)]
```

同一个冻结 rho nuisance 区间与等尾 alpha 下，因此只需直接解 `K=0…32` 的 33 个 rational Bernstein root inversion，再将 `K=33…64` 精确镜像；不是用插值或拟合外推。`n=6` 全计数 Bernstein 系数符号反射的 exact Fraction 回归，以及 root-bracket 反射/外舍入单元测试通过；区间诊断测试 **8 passed**。n=64 主 profile 使用 `rho∈[0,0.9]`、`alpha=1/75`、theta bracket 宽 `0.01`、rho tail bracket 宽 `1e-4`、最多 32 次 theta iteration、每次 tail 最多 64 次 rho subdivision、4 个 CPU workers。

全族分母 `65/65` 条件区间有效、`0` 失败、`0` 弃权；其中 33 个直接 solver 结果 `33/33` 有效，32 个 exact symmetry rows `32/32` 有效。墙钟 `181.4 s`，直接 solver 累计 worker time `696.0 s`，单 K solver 用时中位数 `20.31 s`、最大 `28.43 s`。区间宽度中位数 `1.7422`、最小 `1.25`、最大 `1.875`；例如 `K=32` 给 `[-0.9375,0.9375]`，说明 nuisance-supremum 小样本界仍然宽。所有 65 个 CSV row 保存 status、端点 bracket、每根调用数和 subdivision 数。图左覆盖全 K 区间并区分状态，右图给直接求解成本。RSS 仅记录 parent process；未聚合 worker memory，不能解读成整组任务峰值。

![连续 rho 下 n=64 的全部 K 区间与精确对称降本](continuous_rho_bernstein_all_k_20261203_v1/all_k_intervals.png)

文字流：`冻结两态模型/rho/alpha -> exact Fraction Bernstein roots for K<=32 -> exact sign-reflection for K>32 -> 65/65 denominator and interval-width plot -> physical-source gate stays separate`。这关闭 synthetic method 的 n=64 all-K CPU inversion 边界，但不证明实际数据来自该 Markov family，不认证独立 block/anchor/reference 联合覆盖，也不读取 sealed data。若拿到获准 source，再将校准层换成有 receipt 支持的真实 bounded block-loss；否则保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-03 理论复核补充：随机 anchor set 与点位 IUT 的依赖条件

对一个事前固定的真目标 $m_*$，令随机集合 $A_*$ 满足 $P(m_*\in A_*)\ge1-\alpha_A$。若三项点位 IUT 在完整联合抽样律下对每个固定 $(j,m_*)$ 零假设都有边际误放行概率不超过 $\alpha_S$，并且算法只在 $m_*\in A_*$ 时可能错误放行，则

```text
P(false release) <= P(m* not in A*) + P(pointwise false release)
                 <= alpha_A + alpha_S.
```

因此仅为这个无条件事件并集界，$A_*$ 可与 score path 共享随机性；不能把“anchor/score 两链不独立”单独当作否定理由。关键前提是点位检验确实在完整联合抽样律下对固定真目标具有边际 size 控制。若已证明的只是“给定 anchor 数据/覆盖事件后的条件 size”，则必须另证该条件覆盖，或提供使 score 检验条件有效的独立性；不能把边际 $\alpha_S$ 偷换为条件 $\alpha_S$。此外 $A_*$ 必须完整落在固定分析域内，越界时整体弃权；若集合覆盖的是 surrogate 而非物理 $m_*$，桥接误差并入总 $C/R$ 一次，不得因重复出现在 set 与 score 两侧而重复扣减。

此论证只支持三比较的 joint pass/abstain，不是整域同时置信带，也不证明当前 anchor 的边际覆盖、score-chain gap/TV 或 candidate-blind E-reference。开工时应将“检验的边际或条件有效性”作为独立 coverage-receipt 字段和图中文字，避免只记录两条链是否独立。连续-rho 区间 helper 与本节 IUT 是不同统计层：它的保证只在冻结的 refresh 两态模型和预先给定的 nuisance 区间下成立。

### 2026-12-03 PR #5 当前树回归复核

在当前 PR #5 的 tracked tree（head `edb36ed`）复跑 `python -m pytest -q tests/test_pion_*.py --tb=short`：**478 passed in 23.17 s**。这是 Pion CPU/synthetic 代码回归，不是对真实链的覆盖率、候选盲 reference、独立 Markov blocks、anchor coverage、`C/R` 共偏差或物理分数的证据。报告中旧的各阶段测试数仍保留为对应当时 commit 的执行记录；本次刷新不重写历史结果，也不改变 `NOT_READY/UNCERTIFIED`、`physical_score=null` 或 sealed-data 状态。

### 2026-12-03 连续参考质量：无噪声投影偏差的区间包络

新增 [`robust_score_mass_interval.py`](robust_score_mass_interval.py)、runner [`robust_score_mass_interval_diagnostic.py`](robust_score_mass_interval_diagnostic.py)、回归 [`../../tests/test_pion_robust_score_mass_interval.py`](../../tests/test_pion_robust_score_mass_interval.py) 和图文报告 [`robust_score_mass_interval_cpu_20261203_v1/`](robust_score_mass_interval_cpu_20261203_v1/)。这是一个明确变窄的连续质量压力诊断：对冻结的 binary64 合成两态 correlator，把其值视为精确输入；在 `m∈[0.30,0.60]` 上，对 `D(K;m)=mean_(t=1..4)[C_K(t)/(A_K(m) f(m,t))-1]^2` 做外向 Decimal 区间传播，其中 `A_K(m)` 是 `t=5..8` 上的无权最小二乘振幅。基础四则运算使用 64 位精度的 `ROUND_FLOOR/ROUND_CEILING`，`exp` 由正确舍入的 `Decimal.exp()` 及相邻 `next_minus/next_plus` 包住（[Python Decimal 文档](https://docs.python.org/3/library/decimal.html#decimal.Decimal.exp)）；细分预算与全部未决质量子盒均写入 summary。

![连续参考质量上的无噪声振幅偏差比区间](robust_score_mass_interval_cpu_20261203_v1/continuous_mass_departure_intervals.png)

图中每根青色竖线是一个 mass 子区间上 `D(local)/D(candidate)` 的外包络；红色斜线区表示振幅/候选风险的正性无法证明或细分预算耗尽，紫色点线是已知真质量，黑点是单点 interval cross-check。`inside_positive_excited` 与 `boundary_positive_excited` 在预算内仍存在未决子盒，故没有给全域上界；`outside_positive_excited` 给出宽外包络 `[0.103431167455,7.825548613704]`，包含等风险 1，不能判胜负；`signed_cancellation` 的外包络 `[0,0.304675787266]` 在此无噪声 estimand 下低于 1。情景分母为 `4/2/0/2`（计划/全域外界可用/失败/全域外界不可用）；子盒分母为 `3169/3144/0/25`，完整边界逐项在 `mass_cells.csv`。测试 **4 passed**，覆盖 outward primitives、指数/周期形状、101 点 dense check 被全域外界包含、预算弃权、图和源/产物 hash。

该量**不是** `statistics.risk()`：没有 covariance weighting、bootstrap variance、有限样本/块依赖或统计覆盖；更不是新物理 score。它只证明在连续单一质量方向上，即使已知合成谱，区间依赖性仍可令分母正性/极值 enclosure 很宽，因此不能用密网格点值替代外包络。流程为 `冻结合成信号 -> 全连续质量盒 outward interval -> 自适应二分 -> 所有子盒闭合才报告全域界，否则显式 abstain -> physical_score=null`。没有读取 PP/A4P、生产/验证/sealed 输入，未改变 v1 evaluator。

**下一步（仅 CPU/synthetic，仍不得宣称物理校准）：**先用共同变量的 Taylor model、中心形式或对早时 `q-1` 向量的联合下界收紧 natural interval，重点消除两个正激发样本中各时刻区间分别跨过 1、导致候选分母下界为零的 dependency problem；比较区间宽度与节点数，并保留 `max_cells=1` 等预算弃权对照。随后将相同外包络扩展到一个冻结 bootstrap panel 的完整 `variance + departure_squared` risk，以检验其与现有 `statistics.risk()` 单点值逐点一致；每个质量子盒必须覆盖所有重采样行，缺失/失败行保留分母。统计层的 simultaneous coverage、dependent-block law、联合 PP/A4P confidence set、独立 source/anchor/reference receipts 仍是单独未决门；不得用本节的解析 enclosure 关闭它们。

### 2026-12-03 连续参考质量的二阶 Taylor 与完整 bootstrap-risk 区间

在无噪声区间包络之后，新增 [`robust_score_mass_taylor.py`](robust_score_mass_taylor.py)、[`robust_score_mass_taylor_diagnostic.py`](robust_score_mass_taylor_diagnostic.py)、[`robust_score_mass_ratio_taylor.py`](robust_score_mass_ratio_taylor.py)、完整风险 helper [`robust_score_mass_bootstrap_interval.py`](robust_score_mass_bootstrap_interval.py) 及 runner [`robust_score_mass_bootstrap_diagnostic.py`](robust_score_mass_bootstrap_diagnostic.py)。对应回归为 [`test_pion_robust_score_mass_taylor.py`](../../tests/test_pion_robust_score_mass_taylor.py)、[`test_pion_robust_score_mass_ratio_taylor.py`](../../tests/test_pion_robust_score_mass_ratio_taylor.py)、[`test_pion_robust_score_mass_bootstrap.py`](../../tests/test_pion_robust_score_mass_bootstrap.py)。两个图文报告分别为 [`robust_score_mass_taylor_cpu_20261203_v1/`](robust_score_mass_taylor_cpu_20261203_v1/README.md) 与 [`robust_score_mass_bootstrap_cpu_20261203_v4/`](robust_score_mass_bootstrap_cpu_20261203_v4/README.md)。

对先前无噪声 departure-only estimand，二阶形式在每个子盒上计算

```text
D(m) ∈ D(m0) + D'(m0) (m-m0) + 0.5 D''(I) (m-m0)^2,
```

其中 $D'(m_0)$ 为 point interval，$D''(I)$ 由共享质量变量的 interval jets 外包，并与原 natural interval 求交。natural 和 Taylor2 使用相同 `[0.30,0.60]` 域、4 个合成谱、每情景 1,024-cell 预算与 ratio-width `.05`。在 `outside_positive_excited`，natural 有 1,024 个叶、2 个预算未决盒，风险比外包宽 `7.722117`；Taylor2 在 264 个叶上闭合为 `[0.887329,0.971083]`，宽 `0.083754`，本合成 estimand 下整段低于 1。`signed_cancellation` 两者都闭合，宽度从 `0.304676` 降到 `0.292642`，细胞数从 91 降至 33。`inside_positive_excited` 与 `boundary_positive_excited` 两法均未能给出全域界；Taylor2 的 unresolved mass 总长度分别约 `0.194852` 与 `0.286084`（natural 分别 `0.212109` 与 `0.296951`）。4 情景 × 2 方法的全域有限界分母 `8/4/0/4`；这不是全域质量域都闭合。图左为外包络/未决区，图右为 natural 对 Taylor2 的外界宽度及保留未决质量长度。

在一个窄子盒 `[0.405,0.4055]` 上，进一步把 Taylor 展开施加到**整个比值** $D_l/D_c$ 的 pilot 没有胜过“分别收紧两个 $D$ 再相除”：natural 宽约 `135.873`，分量 Taylor2 宽约 `5.3754`，直接比值 Taylor2 宽约 `6.7478`。专用回归检查了该直接比值外界包含 21 个 point-interval cross-check，但也锁定了本夹具下较宽这一结果；后续先保留分量 Taylor2，不将“共享分子分母导数”描述成已证改进。前一轮一阶 center/mean-value 试探没有形成 hash-bound artifact，观察到同预算 unresolved 数未下降；它仅作为探索记录，不纳入本节的报告分母。

之后按 `statistics.risk()` 的定义，构造固定 synthetic 8-block/3-channel 两态面板，使用共同的 12 行 bootstrap index 矩阵、同一组参考拟合 bootstrap masses，以及每候选臂固定的晚时 inverse covariance。窗口沿用协议中的 amplitude `[6,7,8]`、score `[2,3,4,5]`，中心质量只在诊断域 `[0.38,0.42]` 连续变化；risk interval 明确包含

```text
mean_t sample_variance_b(q_b(t), ddof=1) + mean_t (q(m,t)-1)^2.
```

固定 bootstrap masses 使第一项与中心质量无关，故先用 pairwise 方差恒等式
`sample_variance = sum_(i<j)(q_i-q_j)^2/[B(B-1)]` 得到 outward 常量区间，再对中心 departure 加二阶 Taylor remainder。区间平方单独使用非负 `square()` 运算；不可把同一残差的通用区间乘法 `x*x` 当平方，否则跨零盒会产生假的负下界。脚本每个 mass point 另调用原 `statistics.risk()` 作实现交叉检查；9 个点的最大绝对比值差为 `8.72e-14`，预先报告检查阈值为 `1e-10`。这是公式与 binary64 point path 的容差核对，不是 NumPy 舍入外向证明。

![Complete variance-plus-departure synthetic risk over continuous mass](robust_score_mass_bootstrap_cpu_20261203_v4/complete_risk_mass_profile.png)

图左给所有质量子盒的风险比区间，斜线标出未决盒；natural 在 512-cell 预算下有 5 个未决盒（其中最后一个未能证明幅值拟合分母为正），无完整全域比值。Taylor2 在 99 个叶上闭合、0 个未决盒，外包络 `[0.00718859,10.88861268]`。图右将 9 个 `statistics.risk()` point ratios 及等风险线 100 放在同一对数轴上；点值从约 `0.0169` 到 `3.4008`，跨过 1，Taylor2 全域包络也跨过 1，故不能给候选胜负。完整风险的场景分母 `2/1/0/1`（计划/有限全域界/失败/弃权）；叶盒分母 `611/606/0/5`。report source hashes `7/7`、README/summary/CSV/PNG hashes `4/4`。

本轮新增专用回归 **11 passed**（bootstrap 4、departure Taylor2 5、direct-ratio Taylor2 2）；`py_compile`、`git diff --check` 通过。没有读取 PP/A4P、生产或 validation blocks、gap/holdout、sealed files、gauge 或 propagator；`statistics.risk()` 的 synthetic panel 也设 `require_valid=false` 且不构成候选有效性测试。尚缺完整 binary64 outward proof、冻结质量域/coverage receipt、真实 block law、联合 PP/A4P reference set、anchor/source lineage、候选盲校准和物理 reference。故此区间仅证明 **Taylor2 有能力在指定 synthetic panel 上完成完整风险比的连续盒封闭，而 natural interval 在同预算下未闭合**；由于外界极宽且包含 1，不支持校准 GO 或物理排名。状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一步：**针对 full-risk Taylor2 的外包络宽度做一个有停止规则的 dependency-pressure profile（固定同一已生成面板，只比较 `max_cells` 与 ratio-width，不重采样/不改 estimand）；若有限资源下外界仍包含 1 或宽度不降至预先声明的判别精度，就停止扩大这一合成面板，将投入转到真实 receipt intake：依次记录独立 Markov/block coverage、joint reference/anchor 质量集和真实 source/covariance hash。直接 quotient-Taylor 只有在窄盒回归先显示稳定优于 component-Taylor 时才重新考虑。任何 synthetic interval 都不替代真实 data/authorization gates。


当前 PR #5 分支在本轮完整回归：`python -m pytest -q tests/test_pion_*.py --tb=short`，**493 passed in 24.42 s**。此结果覆盖本轮连续质量 Taylor / 完整 bootstrap-risk synthetic 实现；不验证真实块依赖、独立 reference/anchor 覆盖、source lineage 或 sealed 物理数据，也不提升 `NOT_READY/UNCERTIFIED` 与 `physical_score=null`。

### 2026-12-03 完整风险比的固定面板依赖/资源压力 profile

按上一节的停止规则，新增 [robust_score_mass_bootstrap_dependency_profile.py](robust_score_mass_bootstrap_dependency_profile.py)、[定向回归](../../tests/test_pion_robust_score_mass_dependency_profile.py) 与[最终图文报告 v3](robust_score_mass_bootstrap_dependency_profile_cpu_20261203_v3/README.md)。脚本只生成一次相同的 deterministic 8-block/3-channel 面板，固定 seed `20261203`、12-row bootstrap indices、reference-fit bootstrap masses、两臂各自晚时 covariance、完整 `statistics.risk()`（bootstrap sample variance + central squared departure）和质量域 `[0.38,0.42]`；18 行 profile 的 panel identity hash 完全相同。唯一变化是 Taylor2 enclosure 的 `(max_cells,target_ratio_width)`：`{16,32,64,128,256,512} × {0.10,0.25,0.50}`。逐格外包络和 unresolved reason 均保存在 `cells.csv` 与 `summary.json`，图同时显示总外界宽度随 cell budget 的变化，以及预算/精度造成的未决质量格数。

![固定 synthetic 面板的完整风险比依赖/资源压力](robust_score_mass_bootstrap_dependency_profile_cpu_20261203_v3/dependency_pressure.png)

文字诊断流：`固定 synthetic blocks + bootstrap indices + fitted masses + covariance -> 同一完整 bounded risk ratio / mass domain -> 只变 cell budget 与 ratio-width tolerance -> Taylor2 子盒外包 -> 记录 outer width、unresolved mass cells、equal-risk 1 是否仍可能 -> 按预设停止条件停掉同面板扩容`。18 个 setting 的 planned/bounded-outer/failed/abstained 为 `18/12/0/6`；12 个有全域有限 outer 的 setting **全部仍包含 1**，0 个排除等风险。`target=.25, max_cells=512` 以 318 leaves 闭合，但 outer 仍为 `[0.007188589455,10.644714314587]`；`target=.50, max_cells=256/512` 以 172 leaves 闭合，outer 为 `[0.007188589455,10.724514365234]`。较紧 `target=.10, max_cells=128–512` 不是更有判别力：可得的外界宽仍约 `4.855×10^6`；其余预算格因 amplitude-fit candidate denominator 未证明为正而弃权。这里“bounded outer”只表示固定输入的质量域风险比 interval enclosure，并不表示 sampling coverage 或物理 calibration。

因此触发停止规则：**不再扩大这组 synthetic panel，也不以放宽 ratio width 获取 GO**。下一工作转为真实 source/receipt intake 的一项最小闭合事务：先绑定候选 blind 的原始 block IDs、source/covariance hashes 与共同 PP/A4P reference/anchor 质量集，再独立证明 block coverage/dependence 及其 alpha ledger；缺任一项便记录 fail/abstain receipt，继续保持 `NOT_READY/UNCERTIFIED` 和 `physical_score=null`。图表、CSV、报告、summary/artifact SHA-256 均由 runner 绑定；定向回归 **1 passed**，`py_compile` 与 `git diff --check` 通过。为避免多条曲线共点时的标签重叠，v3 左图只显示外界宽度，右图显示未决格数；完整 Pion suite `python -m pytest -q tests/test_pion_*.py --tb=short` **494 passed in 24.88 s**，该回归覆盖数值流程，最终 v3 只简化图中重复标签。

### 2026-12-03 Pion receipt intake 的本地输入 preflight

按上一节停止规则，先对当前 PR #5 checkout 做**只读输入清点**，没有访问 sealed/validation/holdout 数据或大 propagator cache 内容。[`d_development_reference_archive_20261125_v1/README.md`](d_development_reference_archive_20261125_v1/README.md) 将该归档限定为 D-development diagnostic，明确说明它“excludes raw correlator arrays and per-bootstrap fit arrays”，且原 D 输入数组不随 archive 打包；同目录 [`manifest.json`](d_development_reference_archive_20261125_v1/manifest.json) 的访问字段也将 E-anchor、validation、gap、shared-holdout、confirmation 和 sealed 标为未访问。当前 `.cache/pion_projection/propagators` 路径不存在。`results/pion_projection` 文件名清点到 6 个 `.npz`，全部是 `replicate_summary` / `mc_replicate_summary` 形式的 coverage/Monte Carlo 报告产物；没有 `.npy`、`.h5`、`.hdf5` 或 `.nc` 原始数组。该清点只能说明当前 checkout 可见的文件，不推断用户机器或外部存储上没有数据。

文字流：`D-development report/figures + synthetic MC summaries -> raw PP/A4P and propagator cache absent from this checkout -> do not synthesize a source receipt -> wait for authorized immutable source package -> verify identity/hashes/ordered IDs/full planned denominator -> compute same-snapshot anchor and block receipts`。所以当前不能把 dependency profile 接成 source-bound calibration，也不能以 archive 内的拟合摘要替代逐块相关函数或 anchor 原始状态。这不是重新打开数据的授权请求：后续 agent 应在获准数据挂载后读取一个不可变 package，并至少绑定 ensemble/generation/split、geometry/boundary/valence action、按序 configuration/state/block IDs、PP/A4P 原数组哈希、folding/map/protocol/covariance hashes、全计划失败状态以及独立 coverage/reviewer receipts；如果支持、joint alpha ledger、source identity 或依赖覆盖任一缺失，就输出带完整分母的 `ABSTAIN`，不删失败行、不用样本极值缩窄支持。

### 2026-12-04 PR #5 checkout 的 source-package preflight 复查

在当前 PR #5 worktree 对任务限定目录作只读文件名/后缀清点，没有读取任何 `.npz` payload、PP/A4P 原始相关函数、propagator cache 内容或 sealed/validation/holdout 路径。`.cache/pion_projection/propagators` 仍不存在；`tasks/pion_projection` 下的两个数组归档均命名为 `synthetic_inputs.npz`，`results/pion_projection` 下六个归档均为 `replicate_summary.npz` 或 `mc_replicate_summary.npz`。Pion TODO 的本地链接目标 `0` 个缺失；这只覆盖当前 checkout 可见文件，不代表外部存储没有数据。

文本诊断：`two synthetic input archives + six Monte Carlo summary archives -> no raw PP/A4P package or propagator cache in this checkout -> no source-bound receipt can be formed -> keep every synthetic calibration conditional -> wait for one immutable authorized package and retain full planned/failed denominator`。因此遵守前述停止规则，不再加大同族 synthetic panel，也不从 replicate-summary 反推 block losses。输入 package 到达后下一步仍是按序校验 source/split/operator/protocol hashes 与 state IDs，再建立同快照的 anchor/reference set、block dependence/coverage receipt 和 alpha ledger；缺失任一项就返回 `ABSTAIN`。状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 理论输入收敛：直接目标集合为主路，全支持逆算符界已排除

这是把已有理论结果转成下一次 source intake 的执行合同，不是新的数据、覆盖率或物理结论。复核发现本 TODO 的 2026-11-30 零模推导（上文第 974 行附近）已经构造出当前 `kappa=0.14`、周期空间/反周期价夸克时间边界下的 Wilson 零模；因此后段“再研究是否有 uniform Wilson inverse bound”现在标为**已由反例排除**，不再要求下一执行者重复构造或扩大同族 synthetic panel。该反例只否定以全 gauge-support `sigma_min(D_W)>=delta>0` 推导通用 propagator-feature bound；它不意味着任何特定 PP/A4P score 已经发散，也不替代 observable-specific 支持/尾部审计。

**本任务采用的顺序：**优先由 candidate-blind E-chain 给出直接覆盖同一物理目标 `m*=a_t m_{pi,0}` 的完整随机目标集合 `A*`，使用既有 PP-even/A4P-odd 联合拟合和冻结的拟合/窗口门。沿用 `[0.1,3.0]` analysis domain、`R=2.9`、三项比较、最小归一化效应 `0.05`、`alpha_A=0.01` 和 `alpha_S=0.04`。要求 `P(m* in A*)>=0.99`；每个完整 `A*` 必须包含在冻结域中，越界即 `ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN`，不得裁切 `A*` 后继续。若 `A*` 直接覆盖物理 `m*`，同一桥已包含在目标集合中，不再重复扣 `C`；若集合只覆盖 surrogate，则将经覆盖的 `C` 一次性并入集合或在平方损失分数上扣一次最坏偏移。anchor set 可与 scored path 共用随机性，条件是每个固定 `m*` 的三项 pointwise IUT 在完整联合抽样律下有边际 size 控制；只有条件 size 的路线仍需给出其条件覆盖或独立来源证据。该依赖结论见上文 2026-12-03 随机 target-set IUT 证明，不是整域同时置信带。

四矩 scalar anchor 只保留为 fallback：必须先给实际 observable 的事前有限支持/尾部证据、完整四矩联合区间、谱截断和目标对齐误差，并满足冻结 `C_U<=0.029`；从当前全支持类不能通过 uniform `D_W^{-1}` 上界补齐这些项。缺一项就让四矩 reader abstain，不能将 `[0.1,3.0]` 经验裁切或历史拟合点值当作覆盖证书。

链依赖的默认拒绝规则也明确化：连续状态空间单轨迹 pseudo-gap 估计仅适用于其明确假设成立的转移核，包括唯一平稳分布、每步对 Lebesgue 绝对连续、Lipschitz transition density 和某个多步密度的统一正下界；若实际 Metropolis/HMC updater 以正概率在拒绝时留在原配置，则转移核含点质量，不满足该方法的逐步绝对连续假设。此时改用能由真实 updater/source 证明的 contraction/minorization、有效有限依赖/依赖图或 genuinely independent full-run receipt；轨迹间隔、ESS、删掉重复拒绝状态及合成 `gamma` 均不替代依赖证据。假设出处：[Karagulyan, Kasprzak & Alquier, arXiv:2610.20007v2, Assumptions 1–4](https://arxiv.org/abs/2610.20007v2)。

文字流程：`candidate-blind E package -> same-target A* and 99% marginal coverage -> A* wholly inside [0.1,3.0] -> fixed-m* pointwise IUT / alpha ledger -> bounded block-risk lower bounds -> release only if all three exceed 0.05; otherwise ABSTAIN`。若 source intake 只能提供四矩 scalar，则改走 `observable support + spectral/tail + C_U<=0.029 + alpha_A=.01 -> full four-moment set -> score`，不能退回 uniform inverse 假设。

**下一执行者的唯一新工作包：**不再重复理论零模或 synthetic coverage；收到授权的 immutable E/score package 后，先绑定有序全计划 IDs、PP/A4P 原数组、fold/map/covariance hashes、失败状态和 reviewer/coverage receipts；随后实际产生 `A*`、证明其边际覆盖和全域包含，按完整 block 分母计算三条同源 LCB，并画出三条 LCB、完整 `A*`、`0.05` 门和 planned/valid/failed/abstained。没有这些 source/coverage receipts 时仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。


### 2026-12-04 stationary 与 finite-plan TV 账本

现有 Markov 方法不应把 TV 只写成一个不带目标定义的数字。收据至少同时声明平稳目标 pi、实际初始律 nu、burn-in 后逐位置/逐 block 的 delta_i=||nu_i-pi||TV、score 支持宽度及覆盖事件针对的 estimand。对于 stationary_target 的事件 E，使用平稳链定理得到概率界后，初始律差异以 P_nu(E)<=P_pi(E)+delta 进入错误概率预算；对 finite_plan_target mu_nu=n^-1 sum_i E_nu Z_i，若统计集中界以 mu_pi 为中心，另扣 bias 1/n sum_i w_i*delta_i，其中 w_i 是 Z_i 的固定支持宽度。有限计划 score 处于 [-1,1] 且有共同 delta 时，这一均值偏移至多 2*delta。前一项是 coverage probability inflation，后一项是目标中心变化，两项不能混记或只保留较小者。

本仓库已有的 finite-plan Markov IUT 校准文字/公式含 alpha 侧 TV 项以及 raw-score 2*TV 均值扣减；本次只补 receipt schema 解释，不移除任一项。直接 A* route 的 score-anchor 联合放行不额外要求独立链：若对每个固定物理 m*，IUT 在包含共同 source/randomness 的完整联合律下边际有效，union bound 即足够；若实现只证明了给定 anchor/reference 数据的 conditional size，则不能以边际定理代替条件有效性。旧历史交接中的 score-chain 独立性须按这一分支条件解读，不作为 A* 主路线的无条件硬门。reference 与 anchor 若跨 source，仍需明确联合抽样律、桥和 alpha 预算。

文字诊断： `同一完整抽样律 -> 分别标出事件覆盖 TV 与 finite-plan 中心偏移 -> 按 target_kind 选择对应修正 -> 计入 alpha ledger -> 校验固定 m* 的边际或条件 IUT size -> 输出 A*、LCB 与完整分母`。这个理论收据格式可直接冻结；实际 updater 的 minorization/TV、真实 block law、A* coverage 与 PP/A4P 来源仍需由生产 receipt 支持。Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-04 path-block gap 与保存 stride 的理论合同

为将已核对的有限状态 path-block 恒等式接到真实单链收据，显式定义时钟。设同质实际 updater `K` 保持 `pi`；每个有序 scored block 含 `L` 个保存态，相邻保存态之间实际执行 `s` 次 transition，则块内首末间隔为 `ell=(L-1)s`；前一块末态到下一块首态间隔为 `g` 次 transition（标准连续、无重叠保存时 `g=s`）。对固定布局、固定 stride、非重叠 blocks，完整 block-chain 满足

```text
||P_B^k - Pi_B||_(L2(Pi_B)->L2(Pi_B))
    = ||K^(k*g + (k-1)*ell) - Pi||_(L2(pi)->L2(pi)),  k >= 1.
```

理由是两块间的条件转移只经由前块末态到后块首态；将 block functions 条件期望到首/末 state，是不增范数的条件期望映射，而完整路径保留首态，故对应的奇异范数等于上述 updater 幂的算子范数。若 source-bound 证明 `||K^m-Pi||<=beta<1`，取

```text
k_min = ceil((m+ell)/(g+ell))
gamma_ps(P_B) >= (1-beta^2)/k_min.
```

该下界只适用于上述同一个 `K`、平稳律、固定保存时钟和完整 block-path kernel；实际执行中的拒绝更新仍按一次 transition 计时。若保存间隔非均匀、跨 blocks 重叠、使用不同 kernel、训练/拟合/成功筛选依赖整条路径，必须针对实际 score process 另证 transfer，不能把这个公式直接套用。完全保留初态并经同一后续 updater 生成路径时，初始整段 block-path law 与平稳 block-path law 的 TV 等于首态 TV；映射成分数后 TV 不增。路径事件的 TV 仍只进入一次概率账，平稳中心的 finite-plan 均值另扣 `N^-1 sum_i osc(Z_i)*delta_i`，两者不合并。

执行收据新增一行即可复核这一映射：`updater/kernel digest, pi definition, L, saved-state stride s, inter-block gap g, actual transition clock including rejections, ordered block IDs, overlap=false, path-dependent selection=false, source-bound (m,beta), initial TV/density bound`。图文流：`actual updater timeline -> fixed non-overlap path blocks -> endpoint-kernel exponent k*g+(k-1)*ell -> pseudo-gap bound -> initial/path TV and finite-plan bias as separate entries -> score coverage`; 任一 mapping 或 source 参数缺失时，依赖门仍 `ABSTAIN`。

### 2026-12-04 Astra 理论收敛：source-root、弱重叠谱与目标共偏差

**冻结的优先交付形状。** E/reference 与 anchor 必须由同一个不可变 package root 捕获；root 逐项绑定 candidate-blind split、ensemble/generation、action/几何/边界、有序 configuration/state/block IDs、PP/A4P 原始数组字节、fold/map/covariance/fit 合同、完整 planned 与失败状态。若客观上使用不同 source，必须在一个联合 root 中分别绑定两边 bytes、lineage、IDs、抽样律与桥接；不能只比较两个独立 SHA 或按行号配对。每个输出 anchor/reference receipt 回链该 root，reader 从同一快照派生支持集和原始 score blocks。

依赖 receipt 至少给出实际 updater/kernel digest、目标不变分布、transition clock（包含拒绝更新）、burn-in、固定保存 stride、block 长度/间隙、ordered IDs、非重叠与 path-dependent selection 标记，以及收缩/依赖证明的输入和独立审阅。初始 TV 和 coverage 分两本账：若有完整 scored-path law 界 `TV(P_nu^path,P_pi^path)<=delta_0`，该概率覆盖修正对同一预先冻结的联合事件只计一次；仅有逐块边际 `delta_i` 时不得减小联合事件的 alpha。finite-plan 目标中心另扣 `B_TV=N^-1 sum_i osc(f_i)*delta_i`，不得拿覆盖失效概率代替均值偏差。receipt 必须分别保存 target kind、`delta_0`/逐块 `delta_i`、覆盖事件、alpha 分配和计算支持宽度。

**目标桥的理论选择。** 主路线让 candidate-blind E/reference 的 `A*` 直接覆盖物理目标 `m*=a_t m_{pi,0}`，要求 `P(m* in A*)>=.99` 且整个 `A*` 落入冻结分析域；此时 anchor 到物理目标的额外桥偏差为零，不再另扣一次。若 `A*` 只覆盖 surrogate，则在同一个联合 source/coverage set 上定义 `C_U=sup |b_target+b_anchor/reference|`，用共同尺度 `R=2.9` 验收 `C_U/R<=.01`（等价 `C_U<=.029`）；不得将相关项各自的 marginal maxima 当独立量拼接，也不得在 `A*` 和 score 两处重复扣同一误差。四矩 scalar route 继续是 fallback，不能用观测样本极值制造支持下界。

**弱重叠限制。** 只要允许未知态具有任意小但非零的 source/sink overlap，有限个时间片的相关函数就不能单独识别最低能量：在已拟合谱上加入正半定残数 `epsilon*v*v†` 和一个较低能态，有限时窗的每个矩阵元改变至多 `epsilon*max_t|K(E',t)|*||v||^2`，但渐近基态能量会变成 `E'`。这是对“无最小 overlap/能隙限制的谱类”的不可识别结论，不声称实际 QCD 必有此态。生产可行集必须包含这类弱态并对 `A*` 作最坏情形，或引用与实际算符/源一致的外部最小 overlap、能隙或尾部证据；仅有拟合点值或有限 `t` residual 不够。

**文本诊断与下一工作包：** `immutable root -> candidate-blind E/reference + anchor -> ordered full-path/dependence + initial-TV receipt -> separate event-alpha and finite-plan bias -> direct physical A* (preferred) OR one joint C/R<=0.01 bridge -> three bounded-risk LCBs and full planned/valid/failed/abstained denominator`。以上冻结的是理论合同，不是实际 source/coverage receipt。收到 source 后只做一次同快照 intake/replay；缺 root、完整失败分母、依赖/初始 TV、99% target coverage 或共偏差界中的任一项，输出 `ABSTAIN` 并保留 `NOT_READY/UNCERTIFIED`，不得用新 synthetic panel 替代。

**轻量测试精简。** 删除历史测试文件 `tests/test_pion_anchor_overlap_tail_diagnostic.py`：其单一用例只重建六个固定 synthetic overlap/tail 场景并校验报告/hash（该文件已不在当前树中）。保留 [`test_pion_anchor_overlap_tail_theory_audit.py`](../../tests/test_pion_anchor_overlap_tail_theory_audit.py) 的独立闭式公式与反例核对，以及 source reader、score、依赖/覆盖合同测试。保留诊断脚本、图和历史输出；本轮未运行测试，删除报告烟雾测试不改变任何物理状态。

### 2026-12-04 Kunshan 指定 source 路径 preflight

只读 SSH 到任务登记的 Kunshan 主机成功（远端 `hostname=login07`），随后只检查 TODO 所列的精确路径：`/data/jinchen/ensembles/S16T16`、`S16T16D`、`S16T16E` 和登记项目目录 `/public/home/acwzoxdwvj/LatticeArena`；四者均不存在。没有搜索远端 home 或其他私人目录。结合本 checkout 中 `.cache/pion_projection/propagators` 不存在，本次可见范围内仍没有不可变 E/reference、anchor、PP/A4P 原始数组或 score blocks package；未创建任何合成物理替代，也未触碰 sealed/validation/holdout 数据。

文字诊断：`authorized exact-path preflight -> SSH reachable -> 4/4 named paths absent -> source denominator remains 1/0/0/1 -> no intake/replay -> Pion NOT_READY/UNCERTIFIED`。该检查仅限上述命名路径，不推断其他未检查存储；下一步仅在可审计 package 按授权路径出现后执行同快照 intake。`physical_score=null`、sealed inputs closed。

### 2026-12-05 输入边界的代码复核与下一次 source intake 契约

**已修复的窄数值问题。** `common_bias_receipt` 的 JSON 浮点 token 现在直接解析为 `Decimal`，不先舍入到 binary64；捕获的 source claim 必须不高于冻结上限 `C/R=.01`，调用方给出的保守值可以大于等于 source claim，但不能小于它。回归用 `.010000000000000000001` 验证拒绝。anchor 的无符号 state ID 在转 `int64` 前先检查范围，严格递增也改为相邻比较，避免 `uint64` 差分回绕。定向验证：`test_pion_evidence_adapter.py` 与 `test_pion_anchor_scalar_reader.py` **31 passed**；这仅覆盖 synthetic receipt/array fixtures。

**仍须由 producer 实现并交付的最小 manifest。** 当前 source-root wrapper 只将 score/anchor 路由 bytes 放进一次捕获，尚未从 `.npz` 原数组解码并验证 manifest 的角色、行号与 slice。下次 intake 的 E-root 应冻结为：`H(domain_tag, RunSpec_hash, target/ensemble/action/BC, ordered member table)`；member table 每行至少含 `(role, generation, chain_id, trajectory_id, state_id, observable, source_file, array_key, row_index, raw_slice_sha256)`。reader 从同一 `SourceByteSnapshot` 解码 PP-even/A4P-odd 数组，按 `(generation, chain, trajectory, observable)` 对 reference 与 anchor 清单做 join；相同状态共享数组时须指向同一文件摘要和同一行，跨文件/跨来源则另给联合抽样律。score root 还需回链事前 RunSpec 和 E-root，并按 frozen planned score IDs 重建每个 arm/block 的真实终态，不能由成功结果反向筛选 anchor。

**依赖/初始偏差收据。** 每条 state→block 映射须保留实际 updater/kernel digest、目标不变律、初态、burn-in、包含拒绝更新的 transition clock、保存 stride、ordered IDs、block 成员、重复状态及相邻 block overlap。若证明完整 scored-path TV 上界 `delta_path`，它只在对应联合事件的 alpha 账中扣一次；若只有逐 block `delta_i`，不得把它当路径事件覆盖，finite-plan 均值另扣 `N^-1 sum_i osc(Z_i)*delta_i`。同时冻结每个 score 的 support、依赖图/伪谱隙或 independent-run 假设、覆盖方法和 alpha 分配。缺参数时留在 full denominator 并 `ABSTAIN`，不得用 ESS、间隔或 toy mixing rate 推导生产覆盖。

**目标与共偏差的互斥主路。** 优先新增 source-bound `target_set_receipt`：绑定 E-root、PP/A4P 联合覆盖集、candidate-blind 谱分支/遗漏态余项、每一分支外向端点及 miss probability；要求总失覆盖 `<=.01` 且完整 `A*` 全含于 `[0.1,3.0]`。直接覆盖 $m_*=a_t m_{\pi,0}$ 时不再二次扣 anchor bridge。仅当 `A*` 覆盖 surrogate 时，才允许 `scalar_bias_receipt`，并从同一联合可行集重算 `C_U/R=sup |s-m_*|/2.9<=.01`；receipt 必须包括共偏差项及其 covariance/谱余项来源，调用者不能覆盖计算值。两种 receipt 互斥；二者均通过现有 bounded-risk IUT 端点 reducer。逐分量 score size `.04` 和目标 miss `.01` 在实际共享抽样律下用并集界，不要求 E/anchor 与 score 独立，也不把依赖性假设藏进 marginal alpha。

文字数据流：`one E-root -> decode source arrays + join E/reference/anchor rows -> freeze RunSpec and full planned score IDs -> chain/path-TV + per-block TV ledger -> direct physical A* (preferred) OR joint C/R receipt -> three paired risk LCBs -> full denominator and independent review`。当前 checkout/登记 Kunshan 路径无 raw PP/A4P package；代码修复没有生成 E-root、`A*`、生产依赖/coverage 或独立审核收据。因此 TODO 保留，`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。后续 agent 只实现上面的 manifest/reader 与负控，不扩增同族 synthetic sweep；真实包仍缺时提交一张 planned/valid/failed/abstained intake 表和弃权原因。
</details>

### 2026-12-04 Astra 理论合同交叉审阅

Astra 只读复核确认剩余边界已有可执行的理论合同：immutable root 同时绑定 candidate-blind E/reference、anchor、原始 PP/A4P/fold/map/covariance 与完整 planned/failed IDs；路径事件的 initial-TV/coverage 概率账与 finite-plan 均值偏差 `N^{-1} sum_i osc(Z_i) delta_i` 分开；首选直接 `A*` 覆盖固定物理 `m*`，要求 `.99` 边际覆盖、`A*⊂[0.1,3.0]`、三条同源最坏 LCB 均严格超过 `.05`，其 `alpha_A=.01, alpha_S=.04` 已冻结。仅 surrogate 路线才用同一联合集合的 `C_U/R<=.01`、`R=2.9`；anchor 与 score path 可共享随机性，但必须证明固定 `m*` 下完整联合律的 IUT 边际 size，条件 size 不能偷换成边际结论。

此审阅没有新增长仿真或测试，也没有发现需要另行选择的理论阈值。剩余唯一工作包是获准 source 到位后的一次 immutable intake/replay，产出 `A*`/coverage、实际链与 TV/依赖、共偏差或直接目标桥、三条 LCB、失败分母和独立 review 图文收据；当前精确路径预检仍为 `4/4 absent`，故不把理论合同标成生产证据，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 Pion source-root runtime binding

`evidence_adapter.py` 现在把 score 与 anchor 的路径输入扁平为 `score::name` / `anchor::name` 后，用一次联合 `capture_source_snapshot` 保存全部可读字节，再拆成 reader/gate 使用的只读视图；调用方分别传入的 snapshots 必须解析到同一个 root，否则整个 statistical stage 直接 `ABSTAIN_PION_SOURCE_ROOT_MISMATCH`。source capture 抛错时也直接 abstain，不再退回只做路径 hash preflight、从而绕过同快照 common-bias receipt 检查的分支。收据增加不披露路径的 root-binding 状态和 snapshot-bundle SHA；哈希校验、same-root 与单次读取只证明本次读取字节及其内部一致性，**不**证明目录不可变、root receipt 权威、成员表完整、source lineage 真实或独立审阅有效。

窄回归在 `tests/test_pion_evidence_adapter.py` 中验证：联合捕获仍可到达 draft-only；不同根快照被拒绝。验证结果：`python -m py_compile ...` 成功，Pion evidence adapter 文件 `16 passed`。文字图：`one package root -> one namespaced score+anchor capture -> per-file digest checks -> same captured common-bias bytes -> same-root gate -> draft-only`；不同 root、缺字节或 digest 不符都在进 gate 前弃权。

**尚未完成的适配器工作：**此处记录时 direct physical `A*` route 尚未接入；2026-12-05 后续条目已补上其 source-bound score-table/IUT replay。当前仍无可用 candidate-blind E/reference 原数组包，代码层 intake 不能生成生产 `A*`、路径覆盖或物理完整分母；继续维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 待执行的 E/anchor 解码和目标集合投影

- [ ] **PRODUCTION_INPUT_REQUIRED** Producer 在候选解盲前固定 RunSpec 和 E-root，并从受信发布记录提供预期 digest。一个 immutable package manifest 列出 E、reference、anchor、score、member table 和 RunSpec 的 source roles/digests；若权威发布物位于不同 root，则 package manifest 同时固定各 root digest 与角色映射，consumer 从同一捕获快照重放。Reviewer 从捕获字节重算 member table 的每个 slice digest。序列化须指定 dtype、shape、轴序、端序、复数实虚排列及取 slice 后的遍历序，保存 source 文件 digest 和解码后 slice digest。按计划的 role/state/observable 键左连并核对 multiplicity。拒绝步允许相邻 time-step 的场内容相同，保留两条 transition 记录。相同 payload digest 不能充当独立样本 ID。
- [ ] **PRODUCTION_INPUT_REQUIRED** 把完整路径事件、实际/平稳初始律、所用 kernel 和有序 blocks 作为同一 coverage claim 审阅。若 anchor、拟合权重或窗口选择由路径估计，事件包含这些变量及其再计算步骤。只给某个固定权重或成功子样本的路径 TV 界时，须另证该界仍覆盖实际选择。事件概率账列 theorem size 与 path-TV 加项，有限计划均值账列每项支持宽度乘边际 TV 再取平均。对同一联合事件仅计一次已证路径界。
- [ ] **PRODUCTION_INPUT_REQUIRED** 将 E 数据反演成有覆盖的可行集 S。对每个仍可行的谱/尾项分支保留已审阅约束、单位和外向端点。直接路线取各分支物理质量投影的**并集**作 A* 的外包，整集合须落在冻结域。fallback 则对同一成员 θ 联合计算 d(θ)=s(θ)−m*(θ)，用全覆盖分割计算 l ≤ inf d、u ≥ sup d，取 C_U=max(|l|,|u|)，以精确 0.029 验收。可行点的最大观测差只是 supremum 的下界。缺全域余项/覆盖或有未排除弱重叠分支时保留该分支并弃权于无法通过的门。记录覆盖方法、所有未剪枝分支、外包及停止精度，供独立重放。此清单未产生物理覆盖或改变现有 score 阈值。

**依赖图和验收记录（待 producer 填写）。** 从冻结的 E/reference、anchor 与 score 的计划键生成 lineage 表，每个 block 一行，列出父链、实际 transition 闭区间、共享初态/RNG、训练或拟合使用的其他 blocks、输出所依赖的随机量及 source digest。另列图的每条边和来源理由、所用着色、对无边两组节点联合独立的证明及其条件变量。transition 时间线描述的是生成顺序；Markov 链中时间不相邻的两组仍可相关。不同 seed 字符串、零样本相关或一张稀疏时间线均不能证明无边。运行时若按给定 reference 条件化，证明须覆盖该条件律。没有这类证明时可按上文对实际 updater 做 path-kernel/TV 证明，缺两类依据则依赖门弃权。

提交一张表或等价文本，逐项列出 `target_kind | event | theorem + source digest | nominal size | path-TV upper | adjusted size | finite-plan bias`。把采用的联合事件和共享随机量写在表中，分别核对 anchor 与 score 的 .01/.04 账。另一表从同一 root 列出计划/有效/失败/弃权 IDs、失败处理、每个可行谱分支的物理质量区间或有符号差区间、三条最坏 LCB 与 .05 的距离。保留全部计划 ID；缺输入时把端点和 LCB 标为未计算。当前缺受信 E/anchor 发布清单、生产路径律和共同谱覆盖证据，仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 C/R fallback 有符号分支外包重放

`evidence_adapter.py` 的 common-bias receipt 已升级到 v2：它要求给出所有声称可行谱分支的有符号区间 `[l_j,u_j]`、branch-set digest 与 branch-coverage receipt digest。reader 从捕获的同一 source bytes 精确重算

\[
C_U/R=\max_j\max(|l_j|,|u_j|)/2.9,
\]

并逐项比较 receipt 声明、caller 上界和冻结的 `0.01` 门槛；拒绝区间倒置、分支 ID 重复、branch-set hash 不符、标量低报或超限。已有 source-root / reference hash / map / review-scope 绑定仍必须通过。定向验证合并进原有 `tests/test_pion_evidence_adapter.py`，**18 passed**，其中含一条故意把标量写成 `0.01`、但分支区间实际给出 `C_U/R=1/50` 的拒绝诊断。

文字流：`one captured anchor receipt -> branch IDs + signed [l,u] -> recompute max_j max(|l|,|u|)/2.9 -> compare receipt/caller/cap -> draft-only or abstain`。这关闭了“只核对一个 caller-supplied C/R 数字”的算术缺口；它不证明 branch coverage digest 的权威性、可行分支完整性、谱尾余项、真实 `C/R` 或物理质量覆盖。直接 `A*` 并集路线和真实 E/reference、anchor、score source package 仍未接入，因此生产 TODO 保留，`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

执行 C/R fallback 时，anchor source map 另需 `branch_coverage_receipt` 的实际文件。reader 从同一快照验证 SHA 后，按严格 JSON schema 检查 `target_reference_sha256`、`anchor_scalar_map_sha256`、`review_scope_sha256`、重算的 signed `branch_set_sha256`、有序且一致的 `branch_ids`、`coverage_scope=all-feasible-spectrum-branches` 与非空 `coverage_method`；该摘要必须与 common-bias receipt 的目标、map、审阅范围和区间行相互绑定。原有 `coverage_receipt` 仍负责 anchor 抽样覆盖。reader 现回报 `branch_coverage_structurally_validated=true`，同时固定 `branch_coverage_authenticated=false`：结构一致不证明发件人身份、原始 E 可行谱集合完整或分支外包有效。错字段/错 IDs/重复 JSON key/缺文件/错 SHA 均弃权；synthetic adapter 回归为 **20 passed**。

文字流程：`same captured anchor bytes -> common-bias signed intervals -> recompute branch-set digest -> strict branch-coverage JSON -> cross-bind E/reference + scalar map + review scope + ordered IDs -> C_U/R arithmetic replay -> draft-only / abstain`。尚待实际 producer 提供 E/reference 与 anchor/score 同源不可变 package、候选盲的谱分支全集和尾项余量、chain/transition/初始律、路径或逐块 TV/coverage 账本、目标质量 `A*` 直接覆盖或完整 `C/R` 共偏差证明，以及外部独立 review。结构收据只能防止内部错配，不能把上述生产门升级；继续保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 Astra 复核：直接 A* reducer 与 finite-plan TV

冻结预测域为 `[0.1,3.0]`、`R=2.9`。若目标 `m` 和每项有效预测 `r,c` 都在该域内，则 `0≤(m-r)^2,(m-c)^2≤R²`；故差值已在 `[-R²,R²]`，clip 不起作用，
`s(m) = (c-r)(2m-r-c)/R²`
对 `m` 仿射。认证失败的计划格固定赋 `-1`。在共同目标区间外包上，固定比较的最坏 LCB 可用两个端点；不同 comparator 可用不同有效/失败掩码，且各自保留完整计划分母。`A*` 若为不相连分支，使用其区间凸包仍是保守外包。该端点结论以目标/预测支持检查通过为前提；域外值应拒绝，不能用 clip breakpoint 网格代替支持合同。

`bounded_block_risk_iut.py` 现接受 `(planned_blocks, comparisons)` 掩码；IUT 对每个比较分别列 `planned/valid/failed`，零有效分量记 `ABSTAIN`，不会从其他比较借用 denominator。`per_block_tv_source_reader.py` 将 JSON 十进制 TV 上界向外转换为 binary64，并把有序 bounds 暴露给 production intake。Reducer 分开记账：完整路径 TV 只作为 score-event 的概率成本一次扣进 `.04`；finite-plan 均值另扣 `B_TV=2/N Σ_i δ_i`，或在没有逐块值时用 `2*TV_path` 保守替代；目标投影 miss 为 `.01`。共享 anchor/score 随机性可由固定真目标点的 IUT + 并集界处理，不要求链独立，但条件 size 不能替代边际 size。返回仍标 `CONDITIONAL_*`，`certified=false`、`physical_score=null`。

**当时尚需执行的 source intake（adapter 接线已由下方 2026-12-05 记录完成，生产 receipts 仍待补）。** 此前 `production_source_reader` 只重放 E、RunSpec、path/coverage、逐块 TV 和目标桥，未读取 score prediction/event 表，也未把它送进 IUT。预期 producer 归档为覆盖完整笛卡尔积 `(score_block_id, comparison_id)` 的有序表（计划数 `4000×3`）：成功行提供有限且在冻结域内的 reference/candidate；经审计的 solver failure 明确标 `authenticated_failure` 并编码 `-1`；缺行、冲突、来源不明失败标 unresolved 并整项弃权。reader 以 ID join，不得按行号配对，并绑定 RunSpec、E-root、score map、lineage、TV receipt 和 review scope。输出每项 `planned/valid/failed/abstained`、两端 sample mean、Markov radius、path-TV event cost、`B_TV`、anchor miss 及距 `.05` 的 margin。图可画三条 LCB 与 `.05` 门；缺 package 时输出相同字段的 `NOT_COMPUTED` 表。此条旧记录仅说明直接 reducer 当时尚未接到生产 reader；当前接线和实际证据边界见下节。

**测试精简。** 删除 `test_pion_ground_overlap_moment_box_screen.py` 中只重复重建报告、重算自存源码/图 SHA、检查 PNG 字节数及 no-clobber 的用例；保留有理数 gap/mass-support 证明和两谱 24-cell witness/分母的行为检查。新增回归只覆盖必要的新行为：每比较独立失败分母、零有效分量弃权、path-TV 与逐块 TV 分账及 TV 上界向外转换；不再新增重复的 synthetic sweep 或 report-hash smoke test。另将 `test_pion_ground_overlap_alias_threshold.py` 的固定 1000-byte PNG 大小阈值改为实际解码并核对非空像素，保留 artifact digest 校验；该图表性检查不是物理门。对应三项定向测试 **3 passed**，其余历史定向结果不变；未运行全套测试，也未使用 production package。

### 2026-12-05 direct A* score-table adapter 接线

**CPU replay 已接线；候选身份现在由 operator stage digest 绑定。** `read_pion_score_prediction_table` 逐 block 检查所有成功 comparison cell 的 candidate prediction 完全一致，并要求 NPZ 内 `candidate_artifact_sha256` 等于已验证 operator stage 的 evidence hash；失败格仍须由独立事件证据认证，结构标签本身不升级为认证失败。`iut_joint_markov_score_decision` v3 保留目标端点及 float64 prediction 的精确 dyadic 值，以 `Fraction` 计算单格得分和完整计划分母均值；用 160 位 `Decimal.ln/sqrt` 的相邻外向端点计算 support-only Markov 半径，再加精确 finite-plan TV 和 anchor-shift 上界，最后有理数严格比较 `1/20`。入口把 reader 的 `stationary_event_size + path-TV` 上界向下传给 IUT，因此 radius 不会使用超过 producer 声明的 stationary-event 水平。输出每 comparison 的两个端点及 exact mean/radius/LCB 字段，可生成六行诊断。现有 `tests/test_pion_evidence_adapter.py` 覆盖错误 candidate digest、同 block candidate 不一致拒收、direct route 和六行端点；本次复跑 **23 passed**，`py_compile` 与 `git diff --check` 通过。

剩余表格来源仍须由 producer/reviewer 提供并绑定；诊断图/文本列 `comparison × endpoint` 六行的 planned/valid/authenticated-failure/unresolved、候选 digest/一致性、精确均值、半径上界、有限计划 TV、LCB 和相对 `0.05` 的余量。生产来源未到时画空值/`NOT_COMPUTED`，不能填合成点。

`production_source_reader.py` 新增 source-bound score prediction archive reader，接受 NPZ schema `pion-production-score-table-v1`，校验 E-root、RunSpec、score-map digest、经验证 operator stage 的 candidate artifact digest、冻结的 4,000 个有序 block IDs 和 F=3 comparison IDs。每格只允许 `success`、`authenticated_failure`、`unresolved`：成功行必须是冻结域内的有限 float64；失败和未决行的预测值必须是 NaN；任何 unresolved 留在完整分母并弃权。`evidence_adapter.py` 的 direct physical `A*` 分支现把同一 captured score bytes 传入此 reader，再核对 run receipt 的 planned/valid/failed/abstained 数与每比较分母，调用精确 decision-only IUT v3。每个比较保留自己的有效掩码；已声明失败格按合同计 `-1`；目标投影和有限计划端点向外舍入；完整路径 TV 只记 score-event 的一次概率成本，逐块边际 TV 另计 `B_TV=2/N Σδ_i`。`A*` 总失覆盖超过 `.01` 时弃权。直接路线显式标记 `target_bridge=direct_physical_A_star` 且不应用 surrogate `C/R`。

文本流程：`one captured package root -> E/reference + anchor target receipt -> score NPZ (4000×3; includes operator digest) -> source hash / ID / candidate / outcome checks -> receipt denominator cross-check -> exact endpoint IUT + path-TV event cost + finite-plan B_TV -> six endpoint LCB rows / .05 margin -> conditional draft or abstain`。表格 reader 的 `authenticated_failure` 是结构字段；当前代码固定 `failure_authority_authenticated=false`，并不验证出具者或失败证据。适配器即使得出条件 IUT pass 也只进入 draft workflow，保留 `certified=false`、`physical_score=null`。

行为覆盖只保留两项必要回归：archive reader 的成功/失败/未决行与分母，以及 production adapter 从 direct `A*` 路由到 source-bound IUT 的接线。本轮把 direct-route fixture 的 `common_bias` 设为 `None`，并运行 `python -m pytest -q tests/test_pion_evidence_adapter.py`，结果 **23 passed in 0.30s**；`py_compile` 与 `git diff --check` 也通过。此项实现不等于生产 intake：当前受检工作树没有受信 producer score archive 或发布者授权，也没有真实 E/reference、anchor、chain/TV/coverage receipts。producer 下一步应按上述 schema 输出完整有序计划表，并给失败行可独立审阅的事件/来源；reviewer 须从同一不可变 root 重放 member/slice digests、目标覆盖、失败分母、逐块依赖与初始律、三条 LCB 和 `.05` margin。缺 source authority、真实覆盖或独立 review 时保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 direct A* 路径与 score/anchor envelope 的共同链绑定

检查发现 direct A* 分支虽然重放了 production score/anchor lineage，却没有像 scalar fallback 一样核对两个 envelope 的 chain ID、gap、初态 TV、burn-in 和 receipt digests；因此两套分别结构完整但互不相符的声明可能进入 conditional IUT。现已将这项核对抽到 production 两路共用入口：envelope 的 chain ID 必须等于 source lineage；`gamma_ps` 与 path-TV 数值须分别和 source receipt 精确相等，因为 IUT 使用这组值；burn-in 的 count 与 unit 也须和 lineage 完全匹配（anchor state 与 length-5 score macroblock 不可互换）；chain、gap-proof、coverage/TV 的 envelope hashes 必须逐一绑定 reader 从同一 captured source 读出的 digest。anchor 的 coverage alias 也绑定同一 path-coverage bytes。任一不符即在进入 direct IUT 或 C/R fallback 前 `ABSTAIN`。

direct IUT 的 `target_set_coverage_receipt_sha256` 现在绑定含目标分支区间的 `target_receipt_sha256`，并单列支撑覆盖结论的 `target_proof_sha256`。直接物理 A* 路径不再要求无关的 `score_anchor_independence_receipt`：固定真目标下 IUT 的边际 size 与 `.01 + .04` 并集界允许共享随机性；scalar C/R fallback 仍保留该路径合同。共同 evidence schema 当前仍要求 anchor scalar-map 元数据，故 producer 应明确它作为 target projection map 的定义/哈希，不得仅为满足旧字段伪造另一物理量。

文字诊断：`one composite root -> source reader replays score + anchor path/TV/gap/target -> both envelopes must match those same chain IDs and receipt digests -> direct A* IUT (or joint C/R fallback) -> conditional draft / ABSTAIN`; 当前 source hash 和链声明匹配只证明包内一致性，不证明发布权威、真实覆盖、依赖定理前提或 reviewer 独立性。定向回归覆盖 direct route 的成功重放、chain-ID mismatch 拒绝、非 Markov mode 的受控 abstain 及 target/proof digest 分离；真实 E/reference、anchor 与 score producer package 仍缺，三个生产 checklist 不勾选，状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 Astra 理论补齐：同源 E、anchor 覆盖与 C/R 共同偏差

**最小来源合同。** 不要求 reference 和 anchor 各自复制一份 E 数组：同一 immutable candidate-blind E-root 可以同时提供两种角色，但两个角色的成员表必须回指同一 root、同一按序 state ID 与同一 PP-even/A4P-odd correlator 原数组字节摘要；对重叠行核对 source slice，列出共享/独有状态。score root 另绑定冻结 RunSpec、候选 artifact 和预先固定的 score block IDs。跨 root 或跨链只有在联合抽样律、目标对齐和额外误差预算都可审时才接受；文件名不同、ID 间距或 seed 标签不能替代独立性证明。

**依赖与初始律。** anchor 的状态单位和 score 的 length-5 block 单位分别列计划、transition clock（含拒绝更新）、updater、初始律、burn-in 与首观测前的实际 transition 数。Markov 路线须把经证明的 pseudo-gap/浓缩界用于实际 block kernel，并提供初态到平稳律的路径 TV；若从平稳中心界推到有限计划均值，另按逐 block 边际 TV 扣 $B_{TV}=2N^{-1}\sum_i\delta_i$。完整路径 TV 只在相应事件概率账中扣一次，不能用逐块边际和替代联合路径界。receipt/hash 重放只验证声明内部一致，不能估计实际 gap、TV 或链独立性。

**目标桥接选择。** 优先使用已接线的直接 $A^*$ 路线：从同一覆盖事件下的相关函数/允许谱可行集投影得到物理质量集合，并直接要求目标 $m_*$ 落在其并集；若该集合确实覆盖物理目标，scalar 共偏差项不再重复扣减。若必须退回 anchor scalar $s$，则对所有可行谱分支同时证明
\[
C=\sup_{\mathcal M}|\mathbb E[s]-m_*|\le 0.01R=0.029,
\]
并把同一 target receipt、scalar-map digest、分支全集及独立 coverage/review 绑定到 E-root；只用有效质量点值、最佳拟合或有限时间片不能给这个上界。此 fallback 还须从有符号分支重算 $C/R$，再接回完整 score-table/IUT，而不能停在算术桥接。

**下一位 agent 的诊断输出。** 用一张表或文字流程列 `root/hash | reference 与 anchor 同行映射 | updater/chain/initial law | path TV 与逐块 TV | target route | branch coverage | C/R 或 A* hull | score planned/valid/failed/abstained | reviewer`。数据缺失时字段标 `NOT_COMPUTED` 并注明缺的 source receipt；不从合成 fixture 填 production 分母。流程为 `同一 E-root -> 两角色逐行映射 -> 链/初始律/coverage 审核 -> A* 投影，或 scalar mean box - signed C/R branches -> 4000×3 score ID join -> TV/alpha/LCB -> conditional draft 或 ABSTAIN`。scalar route 的 source-bound target interval 与 IUT 接线见下节。没有授权的生产 E 数组、真实 updater/初态、完整谱覆盖、独立 reviewer 或失败事件证据；本段不关闭任何生产 TODO，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 surrogate C/R target-set 与 source-bound IUT 接线

修复了上一版的实际软件断点：scalar fallback 以前只校验 signed `s-m*` 分支与 $C/R$，没有用 anchor 数据形成 scalar mean interval，也没有进入同一 score-table IUT。现在 reader 要求该路线使用已冻结 `anchor_scalar_reader` 的 map ID/hash，从同一 E-root 的全部 `PP_n0` 行重算每个状态的 folded-PP `m_eff(4)`；任一行无效即保留 `planned/valid/failed/abstained` 计数并整项弃权，不删样本。以 source-bound anchor `gamma_ps`、path TV、burn-in 和 `.01` 事件预算调用 Markov vector-mean box；浮点 α 向下、TV 向上、gap 向下转换，保持外向覆盖。

若 anchor 标量均值盒为 $S=[s_L,s_U]$，全部可行分支的 signed difference 为 $D_j=[d_{j,L},d_{j,U}]$、$d=s-m_*$，则逐支物理目标集为 $M_j=S-D_j=[s_L-d_{j,U},s_U-d_{j,L}]$，最终使用所有 $M_j$ 的 hull。它必须完整落在冻结 `[0.1,3.0]` 分数域；不做 clipping。完整 target miss 是 anchor mean/path event 加 branch-projection miss，且不超过 `.01`。score event 仍按 source-bound score path ≤`.04`；用联合界 `.01+.04` 控制，无需假设 anchor 与 score 独立。`C/R` 已经通过 `D_j` 扩张目标区间，不再重复扣 `anchor_score_shift`。

direct A* 与 scalar C/R 两路现在共用 `4,000×3` 有序 score table、candidate-artifact digest 检查、每 comparison 的 planned/valid/failed/unresolved denominator、有限计划 TV 及 decision-only Markov IUT。scalar 路的 composite target-set digest 绑定 E-root、原始 target/proof bytes、scalar-map 与实现 hash、逐状态均值盒、anchor lineage/coverage/proof/initial-law hashes、signed branches、物理质量分支和总 miss。结果仍只是 `CONDITIONAL_*`/draft，`certified=false`、`physical_score=null`。

文字流程：`同一 captured E/root -> PP_n0 全行 -> 固定 m_eff(4) map -> anchor Markov mean box -> 每个 m*=S-[s-m*] branch -> target hull/domain/alpha -> 同源 4000×3 score join -> exact target-endpoint LCB / .05 -> conditional draft 或 ABSTAIN`。测试复用 `tests/test_pion_evidence_adapter.py` 中的 production intake fixture 和一条 route-parameterized adapter 测试：合成 `m_eff=1.5` 仅验证区间方向、source hash、分母和两路 IUT 接线，不是物理结果。实际 producer/coverage/source authority/reviewer 仍缺；继续保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 Astra 理论界复核与 C/R 算术修正

对同一 source-bound Markov 四矩盒，记逐状态 $r=v/u\in[a,b]$、$c=E[r]$、$w=E[ur]/E[u]=E[v]/E[u]$、$g(r)=\operatorname{acosh}(r)$。凹性给出仅用支撑和一阶矩的尖锐界
\[
\ell_{a,b}(c)-g(w)\le E[g(r)]-g(w)\le g(c)-g(w),\qquad
\ell_{a,b}(c)=\frac{b-c}{b-a}g(a)+\frac{c-a}{b-a}g(b).
\]
割线下界由仅取 $a,b$ 的端点混合达到，Jensen 上界由点质量达到。实现用同一已覆盖的 $(c,w)$ 外向区间，经 Decimal `sqrt/ln` 和向外浮点转换求界，再与既有权重移位/Taylor 方差界相交；这是同一 moment-box 事件的确定性后处理，不增加 alpha。没有可行分布的输入盒会在两条外包无交集时弃权。此项收紧 `E[acosh(r)]-acosh(E[v]/E[u])`，不替代 signed spectral tail、source coverage 或 $C/R$ 的生产证明。

同时修复 `common_bias = abs(Decimal endpoint)` 的精度缺陷：Python Decimal 的一元 `abs` 会按全局上下文舍入，可能把 $1+2^{-100}$ 向内变成 1；现改用 `copy_abs()` 保留端点，再将最终值向外转成 binary64。现有 `tests/test_pion_anchor_nonlinear_bridge.py` 扩展了一个二态包络断言和一个低于 Decimal 默认有效精度的预算边界回归，定向结果 **13 passed**。这些 CPU fixture 不提供实际 $r$ 支撑、谱尾界、anchor 链覆盖或独立 review。

文字诊断：`同一 E/root 与预声明 [a,b] -> 同次覆盖的 c=E[r]、w=E[ur]/E[u] 区间 -> Taylor/Jensen 与 chord/Jensen 两个外包 -> 求交并传播 spectral/alignment -> 有向舍入 C/R -> score IUT 或 ABSTAIN`。实际支撑、初态 TV/gap、全谱目标覆盖、source authority 和独立 reviewer 仍未提供；TODO 生产门保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 C/R scalar-map 与四矩桥数值同源

Astra 复核发现 anchor scalar reader 与四矩桥虽代数等价，实际一个先按最大分量缩放再作 binary64 除法，另一个直接形成 `v/u`；对 folded `(C3,C4,C5)=(1,1,5)`，两个入口得到相差 1 ULP 的 `r`，`acosh` 也不同。现将 map 升为 v2：从输入 binary64 的精确 dyadic 值用 `Fraction` 形成 `(C3+C5)/(2*C4)`，ratio 只作一次最近舍入；桥接 feature 同时构造 `u*r`，避免 scalar 和 nonlinear bridge 各自实现除法。`acosh(r)` 由 100 位 Decimal 定向区间夹住后取中点 binary64，并以固定 `2^-50` 绝对实现误差界记录在 map hash 中。超出 `[0.1,3.0]`、中间结果非有限或超过这个舍入界的行仍失败并留在分母。

四矩 Markov reader 现在要求 `v` 和 `r²` 恰等于相应 binary64 最近舍入乘积；对 `u*r`、`r²` 的乘积舍入及 exact-ratio 到 binary64 的半 ULP 差，分别扩大 `v/r²` 的支持、均值区间后再进入 Jensen/割线桥。signed C/R 输入明确为 ideal shared-ratio branch；生产 reader 在计算 `C/R`、物理质量集和 target-set digest 前，将每个分支一次性扩大 `[-2^-50,+2^-50]`。`jensen_remainder_interval` 的负端点改用 Decimal `copy_negate()`，避免全局 context 精度介入。

文字诊断：`同一 folded E-row -> exact-dyadic (C3+C5)/(2C4) -> common rounded r + u*r/r² feature -> Markov support and mean boxes widened for product rounding -> exact Decimal acosh enclosure -> ideal signed branch ±2^-50 -> C/R and target hull -> score-table IUT`。在现有 scalar、nonlinear-bridge、production-adapter 三个测试文件中新增/调整最小回归，定向结果 **52 passed**。这证明代码入口的同源算术与条件外包，不证明 E-root 的物理权威、全链支持覆盖、TV/Markov 定理、谱尾、目标对齐或独立审阅；这些 package 仍未到位，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。上游 producer 必须按 map v2 重建 scalar-map bytes/hash，并在 ideal branch receipt 中保留至少 `2^-50` 的 C/R 预算余量。

### 2026-12-05 Astra 路径 TV 理论与 E 行成员表接线

**代码接线已完成。** `production_source_reader.py` 的 `pion-e-reference-anchor-member-table-v1` 从已捕获的 `e_correlators` 重建每个 `(configuration_id, trajectory_id)` 的 PP-even、A4P-odd reference 切片摘要和 anchor `PP_n0` 切片摘要；同一个 E-root、原数组 bytes、channel 顺序、dtype/shape/axes 与每行摘要必须逐项一致。现有 production-adapter fixture 已按该 schema 输出 member table；Pion 三个定向测试文件 **52 passed**。这只建立包内来源/行映射一致性，不能认证 root 发布者、E 样本合法性、reference 拟合覆盖或 anchor 统计有效性。

**可接受的初始律推导。** 若目标平稳过程与观测过程使用完全相同的冻结 Markov kernel，且首个保留状态的边际分布分别为 $\mu_0$ 与 $\pi$，包含该首状态的完整隐状态路径满足
\[
\|\mathcal L_{\mu_0}(X_0,\ldots,X_n)-\mathcal L_{\pi}(X_0,\ldots,X_n)\|_{TV}
=\|\mu_0-\pi\|_{TV};
\]
任意固定的相关函数、block score 或预先确定后处理是路径的 measurable projection，其 TV 距离不大于此值。因此，不应把一次初态 TV 乘以 4,000 个样本数；完整路径事件预算记一次，有限计划均值另用逐 block 边际 $B_{TV}=2N^{-1}\sum_i\delta_i$。如果 producer 能证明统一的 $m$ 步 Doeblin minorization $K^m(x,\cdot)\ge\varepsilon\nu(\cdot)$，则 burn-in 后第 $t_i$ 步的边际界可取 $\delta_i\le(1-\varepsilon)^{\lfloor t_i/m\rfloor}\|\mu_{init}-\pi\|_{TV}$，再按真实、包含拒绝更新的 transition clock 求和。拒绝更新不会自动给出 $\varepsilon$；若前置随机选择、训练或适应过程影响确认样本，必须纳入联合初态/整条路径事件或给出独立的条件覆盖证明。

**不能由上述等式代替的证明。** anchor 的单状态 Markov concentration 与 score 的 length-5 block-kernel pseudo-gap 是不同对象；路径初态 TV 不能推出 block gap、stationarity、confirmation/selection 有效性或不同 run 独立。HMC 的接受率、burn-in 长度、不同 seed/ID 也不能自行证明这些条件。producer 要么交付经独审的实际 $\gamma_{ps}$、初始律和路径/逐块 TV 上界，要么提交可复算的 minorization + 初态上界及精确时钟；不能满足时仍按预注册规则弃权，不把理论条件写成已观测数值。

图文诊断模板：一表逐行列 `E-root SHA | config/trajectory ID | reference slice hashes | anchor slice hash | score block ID | transition step incl. rejection | initial-TV/path-TV | marginal δ_i | gamma_ps/block-kernel proof | target branch/A* hull | planned/valid/failed/unresolved | reviewer`。无生产包时保留表头，所有数据量写 `NOT_COMPUTED`；文字流为 `same E-root -> per-row reference/anchor member join -> frozen-kernel initial-TV -> path-event and marginal-mean budgets -> full-spectrum A* or signed C/R target hull -> 4000×3 score IUT -> conditional draft or ABSTAIN`。当前仍缺获准 E/reference bytes、真实链与初态、gap/TV/谱目标覆盖及独立 review，故生产门仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-05 同一 minorization 同时给路径 TV 与块链 pseudo-gap

把 score/anchor 链 dependence 与初始 TV 收据化时，可复用**同一份实际转移核证明**。假设冻结 kernel $K$ 有不变律 $\pi$，并对所有状态有 Doeblin 条件 $K^m(x,\cdot)\ge\varepsilon\nu(\cdot)$。由全域 minorization 得
\[
\|\mu K^t-\pi\|_{TV}\le (1-\varepsilon)^{\lfloor t/m\rfloor}\|\mu-\pi\|_{TV},\qquad
\|K^m-\Pi\|_{L^2(\pi)}^2\le 1-\varepsilon.
\]
第二个不等式可直接从 minorization 推出，不要求 minorizing measure $\nu=\pi$。当 $0<\varepsilon<1$ 时写 $K^m=\varepsilon\nu+(1-\varepsilon)R$；对 $\pi f=0$，由 $(I-\Pi)K^mf=K^mf$ 得 $K^mf=(1-\varepsilon)(I-\Pi)Rf$。Jensen 不等式及 stationarity 给出 $(1-\varepsilon)\pi R=\pi-\varepsilon\nu\le\pi$，所以 $\|Rf\|_{L^2(\pi)}^2\le\|f\|_{L^2(\pi)}^2/(1-\varepsilon)$，最终 $\|K^mf\|_2^2\le(1-\varepsilon)\|f\|_2^2$。$\varepsilon=1$ 时 stationarity 强制 $\nu=\pi$ 且 $K^m=\Pi$。这给出其后 pseudo-gap lift 的 operator-norm 起点；实际 producer 仍须证明全状态 minorization 与不变律。
若保留状态组成长度 $b=5$、连续不重叠、等间距的完整 block-path，令 $d$ 为相邻保存态之间实际执行的 updater transitions 数（拒绝步也计入），则 block kernel $Q$ 的第 $j$ 次奇异范数由 $K^{d((j-1)b+1)}$ 控制。于是与 reader 的 updater-clock replay 一致，
\[
\gamma_{ps}(Q)\ge \sup_{j\ge1}\frac{1-(1-\varepsilon)^{\lfloor d((j-1)b+1)/m\rfloor}}{j}.
\]
其中 $K^m$ 的全域 Doeblin minorization 给出 $\|K^t-\Pi\|_2^2\le(1-\varepsilon)^{\lfloor t/m\rfloor}$；保留拒绝态的真实 updater 时钟后，代入 $t=d((j-1)b+1)$。若 $\varepsilon=1$ 且指数为零，按零次幂约定 $0^0=1$。运行时取一个预登记的有限 $j$ 就得到可复核的严格下界，不需要数值优化整个 supremum，也不需要另造一份经验 block-gap 估计。不同的 kernel、非均匀 stride、重叠/自适应 blocks、按成功样本删行或路径依赖选择均不适用此 lift，必须另证实际 score process 的 transfer。

路径事件 TV 仍只加一次：若烧入后的首态界是 $\delta_0$，同核 Markov continuation 的整条 scored path 与平稳路径的 TV 不超过 $\delta_0$；block score 的确定性映射不增 TV。有限计划均值则另扣
\[
B_{TV}=\frac1N\sum_i \operatorname{osc}(Z_i)\delta_i=\frac2N\sum_i\delta_i,
\]
因为当前 score 支持为 $[-1,1]$。这两个修正不能互相替代，也不要求 anchor 与 score 独立；必须把二者作为同一联合 coverage 事件中的分开账项。

**目标桥不需要虚构 anchor/score independence。** 物理质量 $m_*$ 固定时，直接路线仍以同一 E-root 的 candidate-blind 可行集 $A^*$ 覆盖 $m_*$，总失覆盖至多 `.01`，且整个 $A^*\subset[0.1,3.0]`；共用 anchor 数据不会产生第二个 bridge penalty。若只能覆盖 surrogate，则在同一联合可行集 $S$ 上直接外包所有共同分支
\[
C_U=\sup_{\theta\in S}|s(\theta)-m_*(\theta)|,\qquad C_U/2.9\le .01.
\]
这是对实际共偏差的确定性上界；不必假设协方差为零或把两个边际最大值当作可独立相加。若选择报告 covariance-based 的较紧界，需另交同一联合覆盖事件和协方差/谱余项来源，不能用 plug-in covariance 代替 $C_U$。

**本次测试代码精简。** `test_pion_ground_overlap_alias_threshold.py` 的三个检查现在共用一次临时报告构建，保留阈值、`4000/4036` 门、PNG 解码和 artifact hash 检查；删除 moment-cone 两个测试中固定输出目录日期的断言，保留数值与真实输出断言。这里只减少重复 builder 调用和路径版本耦合，未删除物理 alias 反例、LCB 或拒绝路径覆盖。

**剩余输入仍是生产证据。** 可由这一核证明同源计算出路径 TV 与 pseudo-gap，不代表已经找到适用于本项目的 $K,m,\varepsilon,\pi$；仍须有 source-bound transition/RNG/kernel 字节和覆盖全目标状态的独立证明。E/reference、anchor 的发布权威、完整原始数组、谱目标覆盖或 signed $C/R$ 分支、全计划 score 表和独立 review 未到位前，表格端点为 `NOT_COMPUTED`，生产状态不变。

### 2026-12-05 Pion 本地数据目录复核

只核对了项目内目录、文件名和占用量，没有读取历史 NPZ 数值，也没有打开 validation split。原主工作树的 `.cache/pion_projection/propagators` 当前为空；`results/pion_projection` 虽约 4.4 GiB，内容是多代 pilot、合成 calibration 与报告输出，能看到 `s16t16_v1` 等旧 run 的 development/validation 文件，但不是一个含受信发布清单、当前 RunSpec、完整 E/reference/anchor/score member table、实际链时钟和 transition/source authority 的 source-bound package。PR #5 当前工作树中的 `results/pion_projection` 约 19 MiB，主要是合同/算法诊断快照，同样不能补这些角色。

可复用项仅限相应历史分析或开发诊断；已公开/已分析过的旧 validation 不能改作本轮候选盲 confirmation，目录大小和 payload hash 也不能推出 Markov 初态、TV、pseudo-gap 或谱覆盖。图文状态：`historical pilot outputs present -> propagator cache empty -> no immutable E/reference/anchor/score root or transition receipt -> no candidate-blind target coverage -> source intake remains NOT_COMPUTED / ABSTAIN`。三个 source/coverage TODO 保持未勾选，`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data 边界不变。

### 2026-12-05 C/R target bridge 的快速不可行筛查

对同一联合覆盖纤维中固定的 surrogate 标量 $s$，若仍有两个可行目标质量 $m_1,m_2$，则
\[
C_U\ge\max(|s-m_1|,|s-m_2|)\ge\frac{|m_1-m_2|}{2}.
\]
因此只要**同一 $s$ 纤维**的可行质量直径大于 $2(0.029)=0.058$（单位 $a_t m_\pi$），该纤维就不可能满足冻结的 $C_U\le0.029$ 门；可在获取完整 score 表前停止这条 scalar fallback 的计算。诊断表列 `fiber/source root | s interval | feasible m_min,m_max | diameter/2 lower bound | 0.029 gate`。不同 $s$ 纤维间的质量跨度不能套用此判据；失败也只淘汰 C/R 路线，不淘汰保留全分支的 direct $A^*$ 路线。此为几何必要条件，不是生产覆盖证明或测量结果。


### 2026-12-05 Astra 补充：C/R 纤维共偏差的完整双侧判据

直径筛查只给必要条件，不能证明 C/R 通过：同一 surrogate 值 $s$ 下即使 $[l(s),u(s)]$ 很窄，整个区间仍可能偏离 $s$。在同一联合覆盖集合内，对每个 $s$ 取覆盖所有可行谱分支的质量外包 $M(s)=[l(s),u(s)]$，直接计算
\[
D_-=\sup_s\{s-l(s)\},\qquad D_+=\sup_s\{u(s)-s\},\qquad C_U=\max(D_-,D_+).
\]
当 $l,u$ 是完整纤维的精确端点时该式等于 $\sup_{s,m\in M(s)}|s-m|$；用向外端点时它是保守上界。只有 $C_U\le0.029$（单位 $a_t m_\pi$）且全谱/覆盖事件成立，C/R 才通过。此前的直径一半大于 $0.029$ 仍可作快速否决；直径一半不大于 $0.029$ 不代表通过。

图或文本表按 $s$ 的覆盖分箱列 s-bin | l(s) | u(s) | s-l(s) | u(s)-s | max directional deviation | 0.029，另给两个全域 supremum。纤维缺失、谱分支未覆盖或仅有可行点而无全域外包时，标 NOT_COMPUTED 并弃权；这不改变 direct A* 路线。此项是几何合同，不需要新增 synthetic sweep 或测试。

**早拒的证据要求：** 要由直径推出 C/R 必败，必须给出同一精确 $s$ 纤维中的两个真实可行质量 witness，且间距大于 $0.058$，或给出经证明的纤维直径下界超过该值。仅有向外外盒的直径上界大于 $0.058$、或把同一分箱内不同 $s$ 的质量端点并在一起，只说明当前外包太宽、不能认证；不得据此宣称物理目标不满足门槛。若无法构造 witness/下界，保留该路线为未决，并继续评估 direct $A^*$。

### 2026-12-05 从实际 updater 时钟重放 minorization 收据

`production_source_reader.py` 的可选 `pion-production-path-coverage-v2-doeblin` 支持 anchor 单状态和 score 非重叠五状态块。每条路线的 `minorization_sha256` 固定 `<route>_minorization` 原始字节，其 schema 为 `pion-updater-doeblin-minorization-v1`，记录整数 `m,j`、精确字符串 `epsilon,initial_tv_upper` 及 lineage、updater、theorem、initial-law 摘要。lineage 绑定 E-root、目标律、包含拒绝更新的实际 transition clock、burn-in 前的原点、保存 stride 和顺序 ID。`m` 用原始 updater 步数，`j` 用块转移次数；同一模块继续支持 v1 的外供 TV 收据。

记保存 stride 为 $d$、块长为 $b$、第 $i$ 块首状态距原点 $t_i$ 个实际 updater 步。reader 对每个完整块重算 $\delta_i\le\delta_{init}(1-\varepsilon)^{\lfloor t_i/m\rfloor}$，首项同时支配整条路径的初态 TV。对指定 $j$ 重算 $\gamma_{ps}\ge[1-(1-\varepsilon)^{\lfloor d((j-1)b+1)/m\rfloor}]/j$。幂的每步乘法在 $2^{-1074}$ 网格上用整数向上舍入，使极小正 TV 保留有效上界。coverage 中预声明的 path TV 上界和 gap 下界只能等于或弱于重算结果。score 的有序 marginal TV 向量直接由这个 coverage receipt 导出，交给有限计划偏移项；路径事件仍只收费一次。

已有 production reader 测试使用 stride 3、非零原点和非整除时钟，核对前两块 TV 与 $j=2$ 块 gap，覆盖过强的 TV/gap 和错绑 lineage 的弃权。生产仍需真实 E/reference/anchor/score 原始来源、覆盖所有状态且对应实际 updater 和目标不变律的 minorization 证明、真实初始律上界、全谱目标或 signed C/R 覆盖及独立审阅。当前生产端点为 `NOT_COMPUTED`，状态为 `NOT_READY/UNCERTIFIED`，`physical_score=null`。

### 2026-12-05 Astra 补充：协方差权重与目标覆盖

reference 覆盖不要求固定拟合工作权重等于真实协方差。最简路线是在读 E 数据前冻结任意 $W\succ0$，只将它用作拟合度量；统计覆盖直接针对同一 E-root 上 PP-even、A4P-odd 原始均值与有限-$T$ 余项的联合可行区域，再保留区域内全部允许拟合分支并投影到 $A^*$。由 $W$ 得出的 plug-in GOF 不能单独证明覆盖。

若改用协方差逆权重，令 $A_0=\Sigma_0+\lambda I$、$a=\lambda_{\min}(A_0)>0$，并在同一来源事件内证明 $\|\Sigma-\Sigma_0\|_2\le\epsilon<a$。则 $\lambda_{\min}(\Sigma+\lambda I)\ge a-\epsilon$ 且
\[
\|(\Sigma+\lambda I)^{-1}-A_0^{-1}\|_2\le\frac{\epsilon}{a(a-\epsilon)}.
\]
固定残差 $r$ 下，二次型变化最多为 $\epsilon\|r\|_2^2/[a(a-\epsilon)]$；若 $r$ 也不确定，必须在同一联合区域上向外优化完整二次型。$\epsilon\ge a$ 或漏掉近简并拟合分支时不能使用逆界，应保留全分支或弃权。

此选择只收紧同一覆盖事件内的数值外包；direct $A^*$ 仍是首选目标桥，surrogate 路仍须满足 $C_U=\sup_{\theta\in S}|s-m_*|\le0.029$（单位 $a_t m_\pi$）。协方差收据不等于 anchor 与目标独立，也不能令共偏差为零。文本诊断列 `E-root | fixed W or Σ source | λ_min(A0) | ε | inverse perturbation bound | all-fit branches | A* hull / C_U | alpha`；无生产收据的格写 `NOT_COMPUTED`。$ε=a$ 为逆界拒绝负控；无需新增随机面板或测试文件。

### 2026-12-05 Astra 补充：总体映射定义域与有限 j 的 Doeblin 检验

**surrogate 的目标总体先要有定义。** 当前 scalar reader 是 partial map：对状态特征 $U=C_{fold}(4)$、$V=[C_{fold}(3)+C_{fold}(5)]/2$，只有 $U>0$、$r=V/U$ 为正有限值、$r\ge1$，acosh 的定向计算满足固定舍入预算且结果落在支持 $[0.1,3.0]$ 时才返回 $s(X)=\operatorname{acosh}(r)$；其余状态拒绝。生产 reader 检查 4,000 个观测行全部有效，只证明这些行可算，不能证明目标不变律 $\pi$ 下 $s$ 几乎处处有定义。即使链独立，坏态质量为 $p>0$ 时仍有 $(1-p)^{4000}>0$ 的概率看不到坏态，因此“4000 行无失败”不是总体支持证明。

surrogate C/R 路线只在以下其一有独立来源证明时继续： (a) frozen map 在目标 $\pi$ 的整个支持上几乎处处定义并有界；或 (b) 事前定义一个对所有状态均有界的 total extension，并让同一目标桥 receipt 直接约束该 extension 与 $m_*$ 的共偏差。不能使用 $E[s\mid valid]$、成功行均值或事后 clipping 充当当前 $E_\pi[s]$；否则 scalar 路 `ABSTAIN`，direct $A^*$ 路仍可单独通过完整目标覆盖继续。表格增加 `map-domain proof | bad-state mass/extension | C_U contribution | target root | reviewer`；缺失项写 `NOT_COMPUTED`。

**冻结的 pseudo-gap 门可用有限候选检验。** 令块长 $b=5$、保存 stride $d$、minorization 步数 $m$，对预先固定的 $j$ 定义 $s_j=\lfloor d((j-1)b+1)/m\rfloor$。Doeblin 推出的下界为 $\gamma_{ps}\ge[1-(1-\epsilon)^{s_j}]/j$。既然冻结门为 $\gamma_{ps}\ge1/5$，寻找某个合格见证只需检查 $j=1,2,3,4,5$，对应条件 $(1-\epsilon)^{s_j}\le1-j/5$；$j=5$ 只有 $s_j>0,\epsilon=1$ 时可行。初态项另核对 $\delta_{init}(1-\epsilon)^{\lfloor(t_0-origin)/m\rfloor}\le0.001$。有限表可避免为一个 supremum 无界搜索；五个值均不通过只说明该 Doeblin 证书不足，不说明真实链的 pseudo-gap 未达标。

reader 对路径首项 TV 与 pseudo-gap 门限采用有资源上限的精确有理数幂：估计结果位数不超过 `131072` bits 时精确计算，更大时回退到逐乘 `2^-1074` 向上网格，可能保守弃权但不会误放行。逐块诊断 TV 继续用向外网格以避免对完整计划反复生成大有理数。已有 `test_production_intake_replays_both_routes_and_rejects_crossed_lineage` 扩展 $b=d=m=1,\epsilon=1/5,j=1$ 边界收据，检验 $\gamma_{ps}=1/5$ 恰好通过；另有稳健通过例 $\epsilon=1/4$ 与拒绝例 $\epsilon=1/8$。若资源上限触发且保守网格落在 claim 另一侧，结果是 certificate inconclusive/ABSTAIN，不是物理 failure。诊断表列 `exact-or-grid | estimated power bits | derived path-TV/gap | claimed threshold | ACCEPT/ABSTAIN`；未增加测试函数或文件。

**公开 correlator 数据不能替换 frozen E 包。** [NPLQCD Zenodo 20433639](https://zenodo.org/records/20433639) 页面列有 pion operator-matrix HDF5，$N_{cfg}=16{,}368$、$N_t=24$，且提供 unblocked 文件。它与当前 $N_t=16$、4,000 个 E 单位、指定 PP$_{n=0,8,16}$/local A4P、同一 reference/anchor root 的合同不符；元数据也没有本任务的 updater/initial-law、全计划 score lineage 与 target bridge 收据。因此它可作不同 ensemble 的格式参考，但不能填 production evidence。本项依据 landing-page 元数据，不表示读取或下载了 HDF5 payload。

文本流程：`frozen scalar map -> prove pi-a.s. domain or total bounded extension -> same-event C_U bridge -> initial TV + finite-j pseudo-gap -> full 4000×3 score table -> joint .01/.04 coverage -> conditional draft or ABSTAIN`。direct 路线独立为 `same E-root PP/A4P -> all finite-T spectrum branches -> A* target hull -> score table -> decision`。两个候选分支在真实 root、链和独立审阅到位前仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-06 Astra 复核与测试瘦身

Astra 复核未发现需要研究者再选择的理论参数。当前可执行合同已明确：reference 与 anchor 共用同一 immutable E-root、同一有序 PP-even/A4P-odd 数据与 state IDs；每条实际 updater/目标不变律均需初始律和路径覆盖收据；direct $A^*$ 要覆盖所有相容有限-$T$ 弱重叠分支，surrogate 要在目标律全支持上定义或使用事前 total extension，并在同一覆盖事件上给出 signed $C/R$ hull。alpha 账户为 anchor/目标桥 ≤`.01`、score ≤`.04`；surrogate 另要求 $C_U/2.9\le.01$。因此缺项是实际 producer 字节与独立审阅，不是理论选择。

**继续执行约定。** 下一位 agent 不再等待研究者补理论参数；直接尝试取得符合 checklist 的原始 producer package，并在同一捕获字节上完成 ID join、路径/初始律/coverage replay、目标桥和独立 review。若公开或已授权来源仍无包，交付逐字段 `NOT_COMPUTED` 清单与 acquisition 路径，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 和 sealed-data 边界；不得以旧 validation、synthetic fixture 或哈希自洽代替 production receipt。

**测试代码精简。** 删除 `test_pion_anchor_bias_feasibility.py` 与 `test_pion_anchor_support_theory.py` 中只重建图文/hash/文件清单的报告 smoke；保留前者的 best-case 与共偏差可行性计算，以及后者的周期谱比值解析反例和非法能量拒绝。缩短 multitime-alias 与三份已保存 Monte Carlo receipt tests，删除重复 artifact/source SHA 遍历、硬编码文件数和整段 README 文案断言；仍检查核心数值、`physical_score=null`、完整计划分母、拒绝重新运行昂贵模拟以及必需图像存在。未新增测试文件或函数；本轮未运行测试。报告图文和历史 artifacts 原样保留。

接收包后的单一诊断路径仍为 `immutable E-root -> reference/anchor member and fit coverage -> updater + initial-TV/dependence receipt -> full planned 4,000×3 score table -> A* or same-event signed C/R bridge -> alpha and C_U gates -> independent review -> score or ABSTAIN`。任一真实来源缺失时输出首缺项和相应分母，不以合成数据、hash 自洽或 reviewer 声明升级物理状态。

### 2026-12-05 本地连续依赖与稳健分数报告复核

这次只归档能改变方法选择的两份图文 CPU 报告；没有新增合成面板或测试代码。

| 报告 | 已观察诊断 | 对生产路线的影响 |
|---|---|---|
| [连续质量区间的完整风险外包](robust_score_mass_bootstrap_cpu_20261203_v3/README.md) | 8 个 synthetic blocks、12 个 bootstrap draws、诊断质量区间 `[0.38,0.42]`。自然区间与二阶 Taylor 区间都因未决子盒而 `ABSTAIN_UNRESOLVED_SUBBOX`；1,024 个质量盒中 11 个未决，Taylor 外风险比约 `[1.69×10⁻⁷,4.86×10⁶]`，跨过 1。 | 该算法目前不能给稳定的全质量比较；它没有质量集合覆盖、真实链依赖或生产来源证明。若实际 E-root 到位，先证明共同质量集合的覆盖并保留配对相关性，再判断是否值得优化外包；不再加 synthetic 扫描。 |
| [连续 rho 的 n=64 资源与弃权诊断](continuous_rho_bernstein_resource_20261203_v2/README.md) | 固定两态 refresh 模型下，65 个计数阈值的 Bernstein 系数 hull 用时约 5.38 s、Python 分配峰值约 2.47 MB；仅 `K=32` 完成双侧区间反演，用时约 15.73 s，区间 `[-0.9375,0.9375]`。同设置 TV 网格需 4,240 个 knots，超过 512 上限而回到 `[-1,1]` 并弃权。 | Bernstein 路线在单个阈值可运行，但报告没有完成所有 65 个阈值的区间反演，也不证明真实 score-chain 属于该 Markov 模型。路径依赖仍须来自实际 updater/initial-law 收据。 |

质量区间图中的斜线区域是保留的未决盒；右图显示点值交叉核对不能替代外包区间。文字流：`合成配对块与 bootstrap masses -> 连续质量盒细分 -> 未决盒保留在分母 -> 外风险比仍跨 1 -> ABSTAIN`。这些结果只支持方法边界，不改变 `NOT_READY/UNCERTIFIED`、`physical_score=null` 或 sealed-input 状态。

![合成质量区间的风险外包与未决子盒](robust_score_mass_bootstrap_cpu_20261203_v3/complete_risk_mass_profile.png)

### 2026-12-06 可选 partial-map total extension 的共偏差界

这是预注册后才可采用的**替代 surrogate estimand**，不回写旧的 valid-only 数值，也不改变 direct $A^*$ primary。将 frozen scalar map 在 $D_{good}$ 上的值保留不动；对 $U\le0$、$r<1$、非有限或舍入预算失败等 $D_{bad}$ 状态，固定扩展值为支持 $[0.1,3.0]$ 的中点 $c=1.55$。扩展后 $s_{ext}$ 对所有目标状态有定义。令 $p=\pi(D_{bad})$、$m_*\in[0.1,3.0]$，并在同一覆盖事件内证明 $|E_\pi[s\mid D_{good}]-m_*|\le b$，则
\[
|E_\pi[s_{ext}]-m_*|
\le (1-p)b+p\,\sup_{m_*\in[0.1,3.0]}|1.55-m_*|
= (1-p)b+1.45p.
\]
若收据只给 $p\in[0,p_U]$、$b\in[0,b_U]$，保守共偏差界为
\[
C_U^{ext}=\max\{b_U,\ (1-p_U)b_U+1.45p_U\}.
\]
它必须通过既有 $C_U\le0.029$ 门，且 $p,b,m_*$ 的界须属于同一个覆盖事件。若 $b_U\le0.029$，仅由此充分界可通过所需
\[
p_U\le\frac{0.029-b_U}{1.45-b_U};
\]
特别地，$b_U=0$ 时 $p_U\le0.02$。`p_U` 必须由同一 E-root、目标不变律及路径/初始-TV/依赖定理覆盖坏态指示变量得到；4000 行零失败不能代替总体坏态质量上界。若没有这样的联合 receipt，surrogate 仍 `ABSTAIN`，direct $A^*$ 分支继续独立评估。

文字诊断列 `E-root | frozen extension=1.55 | planned/valid/bad/unresolved | p interval | valid conditional bridge b | joint-event alpha | C_U^ext | 0.029 gate | reviewer`；展示流为 `partial map -> predeclared bounded extension -> same-law bad-mass + conditional-bridge coverage -> total C_U bound -> gate or ABSTAIN`。该公式闭合的是估计量定义和最坏共偏差传播，不提供实际 $p_U$、目标覆盖或生产分数。

### 2026-12-06 理论边界复核：Pion 无待选理论参数

四项理论接口现已由 reader 或上述公式明确，不应再以理论讨论为由暂停：同一 E-root 的 reference/anchor member table 绑定原始数组字节、顺序、通道与 state IDs；冻结 updater 的 Doeblin minorization 和 initial-law 界分别重放整条路径 TV、逐块边际 TV 与 block pseudo-gap；direct $A^*$ 作为目标主路保留全部被覆盖的有限-$T$ 谱分支；surrogate C/R 仅在全支持定义或采用预注册 total extension 后，以同一联合覆盖事件计算 $C_U$。这些合同不假设 anchor 与 score 独立，也不把初态路径 TV 重复乘以样本数。

接收包后的诊断表只需填 E-root/member IDs、reference/anchor slices、initial law 与实际 updater clock、derived path-TV/block-TV/pseudo-gap、target A* coverage 或 signed C/R hull、p_U/b_U/C_U、planned/valid/failed/abstained、alpha 和 reviewer。逐行保留完整计划分母；表中每个端点须能从同一 immutable snapshot 重放。文字流为：one E-root -> reference/anchor join -> actual transition/minorization replay -> full target coverage -> A* or same-event C_U -> score IUT -> review or ABSTAIN。

当前理论合同与 CPU reader 已足以规定如何验收；未计算量仍是外部 producer 必须交付的原始 E/reference/anchor bytes、真实 updater/RNG 与初始律证明、目标谱/共偏差覆盖和独立 review。没有这些来源时把相应字段写成 NOT_COMPUTED，维持 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed；不以合成数据填空。

### 2026-12-06 Astra 补充：允许少量 bad states 的 Poisson-binomial 上界

现行生产 scalar reader 在任一目标行无效时会拒绝整项，且已冻结的零 bad-state 路线不变。若要利用预注册 total extension（坏态映射到固定 `1.55`）而允许少量坏态，须先单独冻结该 estimand 和兼容的 reader/schema；不得把以下公式当成当前 reader 已支持，也不能在看到结果后换路线。

在目标不变律 \(\pi\)、实际 updater \(K\) 和固定检查时钟下，令 \(B_i=1\) 表示第 \(i\) 个 anchor 检查状态属于 \(D_{bad}\)，目标坏态质量 \(p=\pi(D_{bad})\)。若 source-bound Doeblin 证书给出 \(\sup_x\|K^{h_i}(x,\cdot)-\pi\|_{TV}\le\delta_i\)，则每个条件坏态概率满足 \(P(B_i=1\mid\mathcal F_{i-1})\ge r_i(p_0):=(p_0-\delta_i)_+\) whenever \(p\ge p_0\)。首点的 \(\delta_1\) 必须覆盖真实初始律与 burn-in；后续 \(\delta_i\) 用实际包含拒绝更新的相邻 transition-clock 间隔推导。由逐点随机序支配，若实际共观测到 \(k=\sum_iB_i\) 个 bad states，则可用 Poisson-binomial 下尾反演 \(p_U\)：对候选 \(p_0\)，计算 \(\Pr\{S\le k\},\ S\sim\mathrm{PB}(r_1(p_0),\ldots,r_K(p_0))\)；尾概率不大于事前 \(\alpha_{bad}\) 时拒绝 \(p\ge p_0\)，最终端点向上舍入。若 \(k=0\) 且所有 \(\delta_i=\delta\)，退化为 \(p_U\le\min(1,\delta+1-\alpha_{bad}^{1/K})\)。该界只给 bad-mass；还须在同一联合覆盖事件上给 conditional-good bridge \(b_U\)，并验 \(C_U^{ext}=\max\{b_U,(1-p_U)b_U+1.45p_U\}\le0.029\)。

最小诊断表增加 `E-root | planned clock t_i | initial-TV/burn-in | gap h_i | delta_i | bad indicator k/K | alpha_bad | p_U | conditional bridge b_U | C_U_ext | reviewer`；文字流为 `frozen total extension -> same-root clock/Doeblin bounds -> Poisson-binomial lower-tail inversion -> same-event conditional bridge -> C_U<=0.029 or ABSTAIN`。4000 行中零坏态不能单独给出总体坏态上界；缺少真实 transition/minorization、initial-law 或 coverage receipt 时端点仍 `NOT_COMPUTED`，生产状态维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。当前零坏态 gate 继续有效，任何替代需另有预注册与独立 review。

**零坏态路线的样本量预检。** 给定同一联合覆盖事件内的 conditional-good bridge 上界 \(b_U\)，总扩展满足
\[
C_U^{ext}=\max\{b_U,(1-p_U)b_U+1.45p_U\}\le0.029.
\]
当 \(0\le b_U<0.029\) 时，先算 \(p_*=(0.029-b_U)/(1.45-b_U)\)。若每个事前检查点的条件分布距目标不变律至多为同一 \(\delta_q\)，且观测到零个 bad state，则在 \(p\ge p_*\) 下
\[
P(k=0)\le[1-(p_*-\delta_q)_+]^K.
\]
仅当 \(p_*>\delta_q\) 时，有限零坏态样本量才可能通过；最小 \(K\) 由
\[
K_{\min}=\left\lceil\frac{\log\alpha_{\rm bad}}{\log(1-p_*+\delta_q)}\right\rceil
\]
给出，并以向外算术复核 \((1-p_*+\delta_q)^K\le\alpha_{\rm bad}\)。若各点为不同的 \(\delta_i\)，改检验 \(\prod_i[1-(p_*-\delta_i)_+]\le\alpha_{\rm bad}\)；较松的个别点不自动使整条路线失败。若 \(b_U=0\)，则 \(p_*=0.02\)；若 \(b_U=0.029\)，只能由确定性支持证明 \(p=0\) 通过；若 \(b_U>0.029\)，此充分界不通过。 \(\alpha_{\rm bad}\) 必须从既有 anchor/target-bridge 0.01 预算中预先分配，不得另加预算。观测点须按实际 updater transition clock 事前排定，拒绝更新也计步；仅有 \(K\) 个 ID 或名义间隔不够。direct \(A^*\) 仍可保留尚未排除的弱重叠轻态，只要完整投影在冻结域内且六个端点下界均过门；弃权针对漏掉可行态或最坏下界未过门的路线。

**缺失观测按最坏坏态处理，或弃权。** 固定计划时钟上的缺行、解析失败、state/member 对不上或原始 bytes 不可读均列作 unresolved，不能标成已观测的 \(B_i=0\)。若该计划时钟仍可由独立、source-bound receipt 确认，且它对应的 \(\delta_i\)、transition-clock gap 与初始律界完整可重放，可对 bad-mass 上界采用最坏计数 \(k_{\max}=k_{\rm observed}+m_{\rm unresolved}\)，其中每个 unresolved 都按坏态计；这只是一侧保守外包，报告仍须区分实际 observed bad 与 imputed worst-case count。若 root/member、实际时钟或该点 \(\delta_i\) 本身无法验证，则 Poisson-binomial 反演为 NOT_COMPUTED/ABSTAIN。无论哪种情况都保留完整 planned denominator，不删除缺失点、也不把剩余样本数改作新的 \(K\)。只有这些 \(K\) 个计划点都有可验证的时钟/依赖界时，才可用 \(k_{\max}\) 反演 \(p_U\) 并计算 \(C_U^{ext}\)。表格分列 planned / observed-classified / observed-bad / unresolved / worst-case bad count；文字流为 fixed planned clocks -> source/member and transition join -> classify observed \(B_i\) -> unresolved retained and worst-case counted when \(\delta_i\) is certified -> PB inversion -> \(C_U\) gate or ABSTAIN。

### 2026-12-06 Astra 独立复核：Pion 依赖与目标桥已闭合为验收合同

Astra 对照本文件开头的零坏态有限样本界与实际 reader 后，未发现需要再加一条理论路线：现有合同在首个检查点前要求明确 burn-in/实际 transition count，之后要求每个相邻点至少间隔固定 minorization 时间，并将 K 个点都纳入条件概率乘积。因此它比“任意初态首点只用 1 上界”的 N-1 检查点界更强；本轮不采用较弱替代式，也不重复加代码或 synthetic tests。

同一 immutable E-root 的 reference/anchor member 对齐、每条实际 updater 的不变律/初始-TV/Doeblin 或 block-dependence receipt、direct A* 全目标覆盖，以及 surrogate 的 signed C/R 联合覆盖和 0.029 门均已写成明确 intake 条件。remaining items 是真实 producer bytes、覆盖证明前提与独立 review；不把合同完整等同于输入已到。诊断继续报告 root/member join、实际 transition clock、derived path/block TV、target hull 或 C_U、完整 planned/valid/failed/abstained 分母和 alpha。未增加或运行测试；状态保持 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。

本轮按用户要求由 `gpt-6.2-astra` 只读复核当前 TODO 与 production reader；结论是以上数学接收规则已闭合，没有需要补选的理论参数。读入端只接受有限 `float16/32/64` E 数组并精确扩展到 `float64`，未发现此前“宽浮点转型可能丢精度”的风险在当前代码中成立。下游 agent 的下一步是拿到获准 immutable root 后重放 member/slice join、真实 updater 与 initial-TV/path coverage、A* 或 signed C/R bridge 和独立复核；无 root 时逐字段报告 `NOT_COMPUTED`，不要再扩 synthetic 路线或新增测试。


### 2026-12-06 独立理论复核与诊断测试精简

`gpt-6.2-sol` 独立复核与本文件现行合同一致：同源 E/reference/anchor、两条真实 Markov 路径的初态与覆盖、direct $A^*$ 全谱分支或 surrogate signed $C/R$、六个 LCB 和 `.01/.04` 错误预算均已有明确验收规则；没有剩余理论参数要猜。未关闭项仍是获准 producer 原始字节、可重放的实际 updater/目标律证明及独立 review。精确检索 `S16T16` 未定位到可验证的格点 QCD ensemble/raw-correlator 发布；这是有限检索结果，不证明公开来源全局不存在。

按测试瘦身要求删除 `test_report_has_readable_plot_and_complete_source_artifact_hashes`：它只重复验证生成器输出的 PNG 解码与自带 hash 清单。保留同文件的精确 overlap 阈值、`4000/4036` 放行边界、完整分母及 `physical_score=null` 数值断言；诊断生成器、图和报告不变，且该测试文件仍留在来源快照清单中。未运行测试。文字流程：`理论合同已闭合 -> 搜索未取得可核验 E 包 -> 保留物理弃权 -> 删除报告 smoke、保留数值负控与完整分母`。

### 2026-12-06 Pion 替代路线测试代码精简

为降低无效维护量，删除 10 个仅覆盖当前冻结 reader 不消费的替代校准/coverage/report receipt 路线的测试文件，共 33 个测试函数：

- `test_pion_bounded_block_risk_anchor_coverage_mc.py`
- `test_pion_bounded_block_risk_coverage_mc.py`
- `test_pion_bounded_block_risk_independent_anchor_coverage.py`
- `test_pion_bounded_block_risk_markov_coverage_screen.py`
- `test_pion_bounded_block_risk_nonreversible_tv_coverage_screen.py`
- `test_pion_bounded_block_risk_nonuniform_multistate_coverage.py`
- `test_pion_bounded_block_risk_empirical_bernstein.py`
- `test_pion_bounded_block_risk_coverage_receipt.py`
- `test_pion_bounded_block_risk_anchor_coverage_receipt.py`
- `test_pion_independent_run_hoeffding.py`

依据是当前 production intake 只接受 `production_source_reader.py::_read_path` 支持的 Markov path-coverage receipt；这些被删测试分别针对 IID anchor MC、dependency-graph/nonreversible/setwise screen、empirical-Bernstein 与独立完整运行等候选，以及由旧 synthetic MC 输出派生的 receipt。它们均不被冻结的 production reader 或 `evidence_adapter.py` 调用。为保留研究可追溯性，没有删除相应 calculator、诊断脚本、已生成结果、图、协议或 source snapshot。重新选择其中某条路线时，应先补 source-bound reader/contract，再只恢复该路线必要的 focused tests。

保留 `test_pion_bounded_block_risk_contract.py`、`test_pion_evidence_adapter.py`、生产 snapshot/path reader、`test_pion_bounded_block_risk_markov_score.py`、IUT、目标桥、失败分母及数值外包相关测试；这些直接覆盖冻结接口或仍由其调用的数学 helper。`setwise`、`endpoint` 与 varying-Markov helper 的源代码和单元测试也保留，避免删除仍被其它数学模块复用的 primitive。

文字诊断：`frozen Markov reader -> source-bound path receipt -> full denominator + Markov score/IUT -> conditional decision or ABSTAIN`；旁路的 `IID/graph/setwise/endpoint/independent-run MC -> retained historical code and chart -> no active intake consumer -> focused tests removed`。本轮只做静态引用审查与文件清理，未运行测试；生产 E/reference/anchor 字节、真实链覆盖收据和独立 review 仍缺，物理状态不变为 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-06 新增公开 correlator 归档筛查：CERN Pion tarball

对公开 raw-correlator 归档作了一次精确筛查。CERN 2024 dataset 页面说明其包含 pion-like connected correlator 的 HDF5 文件，每条 trajectory 有 `tsource=0…95`、每源 96 个时间片，double real/imag 数组 shape 为 `(96,2)`；列出的 `Pion.tar.gz` 为 444.2 MB，整个相关数据集约 759.1 GB。[数据集页面](https://repository.cern/records/vy9x7-bzn92) 的关联论文使用 domain-wall fermions、physical quark masses。[论文记录](https://arxiv.org/abs/2406.19193)

这个归档没有满足冻结的 `S16T16` E-package 合同：公开说明的 `N_t=96`、domain-wall 作用量与目标 `N_t=16` 任务不同；描述的是 pion-like connected channel，未说明提供本任务指定的 PP-even/A4P-odd 原数组、逐成员 candidate-blind reference 切片、anchor 共根 member table、目标 updater/初始律/coverage 或 signed `A*`/`C/R` bridge。页面还将分量描述为 Wick contraction data，须按论文图表重建完整 correlator；单个文件或最终拟合量不能代替冻结 E-root。故这里只记作 correlator 格式/读取接口的公开参考，不进入任一 planned denominator，不下载 444.2 MB 文件。

诊断流：`public HDF5 lead -> Nt=96 + domain-wall + connected pion channel -> mismatch with frozen S16T16 PP/A4P E-root -> no source/chain/target receipt -> keep NOT_COMPUTED / NOT_READY`。本轮未改变 source 状态、分母或 sealed-input 状态。

### 2026-12-06 目标系综精确检索与当前 checkout 文件筛查

按 `S16T16`、quenched Wilson `\kappa=0.14`、`16^3×16` pion correlator 等精确条件再次检索公开索引，没有发现提供目标 PP-even/A4P-odd 原始 correlator、成员 IDs 或 candidate-blind E/reference package 的匹配记录。结果中可复核的 NPLQCD [Zenodo 20433639](https://zenodo.org/records/20433639) 标注 `N_t=24`、`N_cfg=16,368`，与冻结目标不匹配，且早先 source screen 已记录其不提供目标 chain/coverage 证明。此检索不是对所有未索引或机构内 archive 的穷尽证明。

本地只读扫描限定于当前 checkout 的 `data/` 与 `tasks/pion_projection` 深度 4 的 `.h5/.hdf5/.nc/.npz/.pt` 文件；唯一发现的 NPZ 是 `bounded_block_risk_nonuniform_multistate_coverage_20261128_v1/synthetic_inputs.npz` 和 `bounded_block_risk_independent_anchor_coverage_20261128_v1/synthetic_inputs.npz`，两者均明确为 synthetic 输入，没有看到原始 correlator 包。文字流程：`精确目标参数检索 -> 无匹配公开 E 包 -> checkout 文件筛查 -> 仅两份 synthetic NPZ -> 不形成生产分母/receipt -> 等待可审计的 immutable source root`。不把本次有限搜索升级成“数据不存在”的结论；状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed，未运行测试。

### 2026-12-06 mac mini 精确路径复核

经已登记的 mac mini SSH alias 只执行目录存在性检查：`/data/jinchen/ensembles/S16T16` 不存在（`test -d` 返回 false）。没有列举父目录或读取其他位置。该精确路径未提供本任务缺少的不可变 E/reference/anchor/score root；这是单主机、单路径的负结果，不代表该主机其他位置或其他 archive 均无数据。诊断：`registered host reachable -> exact S16T16 root absent -> no source bytes read -> E/reference/anchor/chain/coverage remain NOT_COMPUTED`；`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed 不变。本轮未运行测试。

### 2026-12-06 scalar-map 当前 schema 与可选坏态扩展的接缝

本轮 Astra 对照 [`production_source_reader.py`](production_source_reader.py) 后明确了一个实现边界：当前 `_read_scalar_map_domain` 只接收 `domain_claim="pi_almost_sure_defined"`、`invalid_state_mass_upper_exact="0"`、支持 `[1/10,3]`，且 receipt 必须绑定同一 `E-root`、target law、冻结 map digest 和 domain-proof bytes。上文允许 `p_bad>0` 的 total extension/Poisson-binomial 公式是可选理论分支，不是当前 v1 intake 可提交的 receipt；接入前须版本化 map、domain receipt 与 digest，在共同目标覆盖事件中计入坏态质量及 alpha，再重算 `C_U`。在此之前，surrogate 只能走当前几乎处处有定义合同，或由 direct `A*` 全谱覆盖独立完成目标桥；不得把 `p_bad>0` 写入现行 schema 或以 synthetic receipt 通过。

同一 reader 已对实际 anchor/score path receipt 重放 `TV_path≤0.001`、`gamma_ps≥1/5` 与 `.01/.04` 路径预算；即使 schema、hash 和算术结构全部重放成功，返回仍是 `STRUCTURALLY_REPLAYED_NOT_CERTIFIED`，coverage/source independence/source authority 仍未认证。故理论合同已足够具体；当前缺项仍是同一不可变 E/reference/anchor 原始数组与有序成员 IDs、真实 updater/初态/路径定理前提、完整 `A*` 或 signed `C/R` 共偏差来源，以及独立审阅。文字流：`frozen scalar-map schema -> exact support/bad-mass check -> current A* or C/R bridge -> structured replay only -> producer bytes and independent theorem review still required`。本轮没有新增或运行测试；Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-06 later existence-only recheck of the pilot cache path

A later exact `test -d` check found that the main checkout's `.cache/pion_projection/propagators` currently exists. This supersedes the older “cache path empty” note only for path existence; no directory listing, file count, manifest, IDs, split, digest, or payload was read. The project README describes this location as an old `S16T16` pilot propagator cache, not as the immutable production E/reference/anchor package. No source role, chain identity, candidate-blind split, or payload integrity has been verified. Do not add it to any planned denominator or use it to certify the frozen target.

Text diagnostic: `known pilot-cache path -> present by exact existence check -> no names/IDs/splits/payload inspected -> E/reference/anchor roles, chain dependence, and coverage remain NOT_COMPUTED`. Pion stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed. No tests were run.

### 2026-12-06 旧公开共享格点目录筛查

DESY 的 [Shared Lattices 目录](https://www.desy.de/user/projects/Lattice/SharedData.html) 自述为 1996 年更新的“曾在群组间共享”的配置清单，并称数据“可能可供使用”，需联系相关人员；它列出 quenched、β=6.0 的 `16^3×24`（100 configs）和 `16^3×32`（149 configs），未列出本任务冻结的 `S16T16` / `16^3×16`。这是可能需要 owner 另行确认的旧 acquisition lead，不含公开 raw links、ordered IDs/checksums、目标 PP-even/A4P-odd correlators 或同源 reference/anchor/path-coverage 收据。邻近 `N_t` 不代替冻结 target，也不计入 planned denominator。

文字诊断：`legacy shared-lattice index -> Nt24/Nt32 Wilson candidates only; access requires separate confirmation -> no S16T16 payload/IDs/chain receipts -> no E/reference/anchor bridge -> remain NOT_COMPUTED`。本轮只读公开目录，没有联系 owner、下载数据或读取 sealed cache；Pion 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-06 精确缓存目录的只读内容清点

在 README 指向的唯一精确路径 `/Users/zhaodianjun/LatticeArena/.cache/pion_projection/propagators` 做只读目录清点：路径存在，但当前普通文件数为 **0**、总字节数为 **0**，目录项也为空。此前记录的 `test -d` 只证明目录存在；README 中约 6.4 GiB / 45 configurations 描述的是旧 pilot 运行，不是本轮检查到的当前缓存内容。这个结果只覆盖该路径，不表示其他主机、备份或来源不存在；它也没有触碰任何 propagator payload。诊断流：`documented cache path -> empty directory at this checkout -> no source bytes/member IDs -> immutable E/reference/anchor intake remains NOT_COMPUTED`。未读取 sealed inputs、未运行测试，Pion 状态不变。

**补充：双 checkout 与本机目标路径核对。** Pion PR worktree 的 `.cache/pion_projection/propagators/` 不存在；主 checkout 的同路径存在但仍为空。本机任务规格指定的 `/data/jinchen/ensembles/S16T16` 也不存在（mac mini 上这一精确路径的先前只读检查同样为 false）。因此本轮可见的两个 checkout 和这两个已指定路径均未提供缓存或目标 ensemble；不据此推断其它主机/备份不存在。文字流：`PR worktree cache absent + main cache empty + local S16T16 path absent -> no local raw producer root -> retain source-dependent gates`。

### 2026-12-06 历史单文件 identity clue

`doc/environment.md` 保留了旧 S16T16 smoke 中 `wilson_b6.0` 的 SHA-256：`a5014e41446fe7ac50556de0b7ff57d8f9b5d9fe7759e7a8d44b24779890a07f`，并记录当时 NERSC parser、checksum、link-trace 与 plaquette 检查通过。按该完整哈希及文件名做了精确公开索引检索，没有得到可取回副本。此 hash 是一个历史文件的 identity clue：若该文件被合法重新取得，可用它做逐字节校验；它不能重建该文件，也不代表其余配置的 hashes、ordered chain、E/reference/anchor role 或 coverage。诊断：`historical one-file hash -> exact public lookup no match -> current local path absent -> no authorized ensemble package -> source/chain gates remain open`。

### 2026-12-06 DOI/archive API 精确查询边界

只读查询 Zenodo Records API 的 `S16T16` 与精确文件名 `"wilson_b6.0"` 均返回 0 hits；DataCite 对 `S16T16 lattice QCD` 返回 0。Zenodo 对字面 `"16^3x16" Wilson lattice` 查询超时；更宽的 `quenched gauge configurations beta 6.0 16^3` 返回大量噪声项，未见相关记录。此为有限查询日志，不是全 archive 不存在的证明；目前仍无可验证的 raw links、配置清单或同源 E/reference/anchor package。文字流：`exact terms -> zero hits; geometry query -> timeout; broad query -> high-noise results -> no source receipt -> keep intake open`。

### 2026-12-06 `hep-lat/0506031` 论文内 raw-data locator screen

对 [Boucaud et al. 原文 PDF](https://arxiv.org/pdf/hep-lat/0506031) 的抽取全文定向检索 `available`、`http`、`NERSC` 均无命中。文章仍直接支持已记录的 gauge-side metadata：quenched Wilson SU(3)、`16^4, beta=6.0`、1000 configs、10,000 updates 热化后每 100 sweeps 取样；但正文检索没有给出 raw-link archive locator。这个负结果只限该 PDF 的文本层，不排除单独 supplement、作者仓库或未索引 archive。

因此按框架状态将该条 lead 记为 `NO_LOCATOR_IN_DOCUMENT`（scope=`article text`），不要再重复全文同词检索，也不要将 1000 计入 Pion planned denominator。只有出现可定位的补充材料、公开仓库文件清单或 archive manifest 时，才继续核验许可、ordered update/config IDs、逐文件 hash、BC 和 chain lineage；取得 links 后还须实际生成冻结 `kappa=0.14` 的 PP-even/A4P-odd arrays、同源 E/reference/anchor、路径覆盖与 target-bridge 收据。文字流：`exact gauge-law paper metadata -> no in-article locator -> no link bytes/IDs -> no valence correlators or same-root E/reference/anchor -> no coverage/bridge -> Pion remains NOT_READY/UNCERTIFIED`。本轮未下载或联系作者，未改变 denominator、`physical_score=null` 或 sealed-input boundary。

### 2026-12-07 `N_t=16` Wilson gauge metadata lead

[Doi et al., hep-lat/0311015](https://arxiv.org/abs/hep-lat/0311015) 报告 quenched SU(3)、标准 Wilson gauge action、`beta=6.0`、`16^3×N_t`（含 `N_t=16`），每个几何 100 个 gauge configurations。它是与 `S16T16` 几何和 gauge-side action 相符的新增文献线索；论文的 valence fermion 是 Kogut–Susskind，测量对象是 condensates，不是冻结的 Wilson `kappa=0.14` PP-even/A4P-odd correlators。全文 locator screen 对 `archive`、`http`、`available`、`qcd.nersc` 无命中；没有 raw links、ordered configuration IDs、checksums 或 chain lineage。

文字诊断：`paper metadata -> exact gauge geometry/action lead -> no archive locator or raw bytes -> no Wilson-valence correlators / same-root E-reference-anchor / coverage bridge -> no denominator change`。它只扩充可追索来源清单；100 不能计入 Pion planned denominator，也不能替代候选解盲前的 E/reference/anchor package。除非出现明确补充文件或 manifest，不重复检索该 PDF；Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。本轮只读论文，没有下载、运行测试或生成物理分数。

### 2026-12-07 DOE Data Explorer exact-source screen

通过 DOE Data Explorer 当前公开搜索表单直接提交只读 metadata 查询：精确 `S16T16` 与 `16^3x16 beta 6.0 Wilson gauge` 查询均为 0 条；较宽的 `lattice QCD` 查询返回 2 条，其中一条是 C103 上的 nucleon correlation-function 数据，另一条是 OSTI Semantic Thesaurus。该 catalog screen 没有目标 quenched Wilson `S16T16` 配置或 PP/A4P/reference/anchor package。结果范围仅限 DOE Data Explorer 的已索引记录，不证明其他 archive 不存在。

文字流：`DOE Data Explorer: S16T16=0; exact geometry/action=0; broad LQCD=unrelated C103 + thesaurus -> no target bytes/IDs -> Pion source intake unchanged`。没有将 catalog 命中计作 planned denominator；Pion 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。公开检索页：[S16T16](https://www.osti.gov/dataexplorer/search/semantic:S16T16/product-type:Dataset)、[几何/action](https://www.osti.gov/dataexplorer/search/semantic:16^3x16%20beta%206.0%20Wilson%20gauge/product-type:Dataset)、[lattice QCD](https://www.osti.gov/dataexplorer/search/semantic:lattice%20QCD/product-type:Dataset)。

### 2026-12-07 历史 PP correlator 近邻来源核对

[Giusti, Hoelbling 与 Rebbi, hep-lat/0108007](https://arxiv.org/pdf/hep-lat/0108007#page=6) 明确报告：从旧 NERSC “Gauge Connection” 取得 OSU_Q60a 的首批 54 个 quenched 配置，标准 Wilson gauge action、`beta=6.0`、`16^3×32`；valence 使用 overlap fermion，并计算局域源的 $G_{PP}(t)$ 与导数 axial-pseudoscalar $G_{VAP}(t)$。参考文献将仓库定位到旧 `qcd.nersc.gov`。本轮只读论文；没有 raw 文件名、ordered configuration IDs/checksums 或 correlator 数组。当前环境对 `qcd.nersc.gov` 的 HTTPS DNS 解析失败，因此未能核验/取得其历史 catalog 文件清单。

这条线索比纯 gauge-side 参数表更接近 correlator 角色，但仍不是冻结的 `S16T16` 包：时间 extent 是 32 而目标是 16，论文只报告 54 个配置而目标计划为 4000 个单位，valence/observable 也不是冻结的 Wilson `kappa=0.14` PP-even/local-A4P-odd 原数组；没有同根 E/reference/anchor/member table、链时钟、score blocks 或 coverage/target bridge 收据。故该文不能进入 planned denominator，也不支持用图中点值重建原始 member 数据。

文字诊断：`paper reports OSU_Q60a + PP/VAP at 16^3×32 -> historical Gauge Connection lead -> target Nt/channel/count mismatch + no raw IDs/bytes or same-root receipts -> no source intake -> Pion NOT_READY/UNCERTIFIED`。不再重复检索该 PDF 或假定旧 archive 仍可访问；只有可核验的 manifest/file catalog 或获准 producer package 出现时，才做同快照 intake。`physical_score=null`，sealed inputs closed；本轮未下载数据、未运行测试。

### 2026-12-07 UKQCD `PP/PA_4` correlator metadata lead

[UKQCD, hep-lat/0110159](https://arxiv.org/pdf/hep-lat/0110159#page=20) 的 Table I 报告了直接包含 $C_{PP}$ 与 $C_{PA_4}$ 的 quenched correlator 数据：`β=5.93, 16^3×32, 684` 配置，及 `β=6.0, 16^3×48, 496` 配置；还列出 `β=6.0, 32^3×64, 70` 与 `β=6.2, 24^3×48, 214`。该文使用非微扰 $O(a)$ improved Wilson/clover valence action；相关 $kappa$ 分别为 `.1327–.1339`（β=5.93）、`.13344/.13417/.13455`（β=6.0）及 `.1346/.1371/.13745`（β=6.2），并提供 LL/FL/FF smearing 相关函数。Appendix B 将 $C_{PA_4}$ 写成反射奇的 sinh 组合、$C_{PP}$ 写成偶的 cosh 组合，故它是通道结构的近邻证据，但不是本任务冻结的 `β=6.0, κ=0.14, N_t=16` 数据。

论文表格与图给出 ensemble metadata 和派生拟合结果；本轮检索未定位原始 correlator 数组、配置 LFN/ordered IDs/checksum、同根 E/reference/anchor 或 updater/coverage receipt。文字流程：`published PP/PA4 + smearing metadata -> Nt/kappa mismatch; valence-action map unresolved -> no raw rows or chain lineage -> no E/reference/anchor/target bridge -> no planned-denominator change`。不以图表点值回填 member table；Pion 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。本轮只读论文，未下载数据或运行测试。

### 2026-12-07 直接 A* 弱重叠门槛复核

逐项核对当前入口摘要、目标桥接章节和仍开放的 producer 收件项后，没有发现“必须先排除弱重叠轻态”的有效规则。直接 `A*` 路线应保留所有与有限-$T$ 数据相容的弱重叠分支；只有来源支持的完整联合谱可行集、其目标质量并集完整落在 `[0.1,3.0]`，且六个冻结 endpoint LCB 都严格高于 `.05` 时才可通过。漏掉可行分支、无法证明覆盖、目标集合越界或最坏 LCB 不过门才 `ABSTAIN`。任何旧 handoff 若要求先排除弱态，按本节与上方直接路线规则更正。

| 输入/诊断项 | 当前值 | 下一步可核验材料 |
|---|---|---|
| 同源 E/reference/anchor 原数组与 member IDs | `NOT_OBTAINED` | 获准 immutable root、source roles/digests、按计划键重放的 slice/member join |
| anchor/score updater、初始律、真实 transition clock 与路径覆盖 | `NOT_COMPUTED` | 同一覆盖 claim 下的 lineage、burn-in、gap/TV 或等价定理 proof bytes、完整计划分母 |
| 直接 A* 或 signed C/R bridge | `NOT_COMPUTED` | 全部未剪枝谱分支的有覆盖投影 hull，或同 root 的 signed branch/C-U 外包与 alpha 账本 |
| 独立复核与六个 endpoint LCB | 未认证 | reviewer 从捕获原始字节重放；保留 planned/valid/failed/unresolved/abstained |

文字诊断：`immutable E bytes → reference/anchor member join → actual path + initial-TV coverage → A* (保留全部相容弱态) 或 signed C/R bridge → full target hull/domain gate → 六个 LCB → release 或 ABSTAIN`。本次只是合同文字复核，没有获得新的生产 byte、coverage theorem 或独立 review；没有新增测试。三个生产收件项仍未勾选，状态维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-07 固定目标中点的失败分母早停判据

在固定 score map、`R=2.9`、计划 `N=4000`、失败块按 `−1` 计分的合同下，可用冻结目标域中点 `m_c=(0.1+3.0)/2=1.55` 作保守早停。对任一比较 `j`，有效块预测与 reference 均在 `[0.1,3.0]`，因此未裁剪的
\[
s_j(m)=\frac{(m-r_j)^2-(m-c_j)^2}{2.9^2}
\]
在 `m_c` 的最大值为 `1/4`。若该比较有 `f_j` 个**已按来源规则认证为失败**的计划块，则其有限计划经验均值至多
\[
\bar s_j(m_c)\le (1-f_j/N)\,\frac14 - f_j/N
=\frac14-\frac54\frac{f_j}{N}.
\]
endpoint Markov LCB 还要减去非负的集中、anchor/数值与依赖误差项，所以不可能高于此上界。若有来源支持的 target hull 包含 `1.55`，而接受要求整段目标域上三个比较的 LCB 均严格大于 `.05`，那么任一比较 `f_j≥640` 已足以否决这次计划：在 `f_j=640` 时上界恰为 `.05`，严格门槛仍不能通过。示例界值如下：

| 已认证失败 `f_j` | 中点经验均值上界 | 对 `>.05` 门的判断 |
|---:|---:|---|
| 639 | 0.0503125 | 此必要条件尚未否决，仍须算完整 LCB |
| 640 | 0.0500000 | 不可能严格通过；可停止该 comparison 的后续评分 |
| 641 | 0.0496875 | 不可能通过 |

该 shortcut 只对满足上述冻结定义、`m_c` 属于获覆盖 target hull、计划分母完整且失败事件已认证的 comparison 有效；`unresolved`、缺失或无法判因的块不能改记为失败，应保留在分母并弃权。它不产生失败标签、coverage 或物理分数，也不影响 direct `A*` 保留弱重叠分支的合同。当前没有生产失败计数，`f_j=NOT_COMPUTED`；这是可供接收器先行应用的确定性上界，不新增合成报告或测试。文字流：`source-backed planned IDs -> classify failure / valid / unresolved -> if m_c in target hull and certified f_j>=640, stop that comparison -> otherwise replay all LCB/coverage gates`。

### 2026-12-07 当前 Markov-IUT / production-reader CPU 回归

运行 8 个仍覆盖当前冻结入口的模块：bounded-block-risk contract、evidence adapter、dependency graph bound、Markov score、IUT、anchor scalar reader、source snapshot reader 与 IUT snapshot integration。首轮结果为 `129 passed, 1 skipped, 2 failed`；复核后两项均为过期测试断言：其一要求诊断 `target` 恰等于十进制端点，但 reducer 保存精确 `11/10,13/10` 并把 binary64 显示值向下外包；其二匹配旧的 TV 预算错误文案。保留 exact-rational score/IUT 与向下外包实现，只把测试改为检查精确有理端点及近似展示值，并匹配当前“initial-law path TV leaves no stationary score alpha”拒收原因。

复跑相同命令结果 `131 passed, 1 skipped`。文字流：`exact target interval -> rational endpoint score -> downward float display enclosure -> Markov radius/TV ledger -> fail-closed snapshot/evidence readers -> regression pass; raw E/reference/anchor and real path coverage still absent`。这验证的是现有 CPU 数值与 reader 合同，不产生真实 chain coverage 或 anchor theorem。E/reference/anchor bytes、ordered IDs、initial-TV/path receipt、目标 bridge 与独立 review 仍未取得；Pion 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-07 固定种子 source-reader / anchor-score / path-coverage 合成端到端演练

执行 `tasks/pion_projection/synthetic_pipeline_e2e_20261207_v1/run_pipeline.py`，只复用仓库现有的 anchor nonlinear-bridge 与 reference-family score 测试 fixture，并生成独立固定种子的 per-block TV/source package（seed=`2026120701`）。产物保存输入字节、reader 输出、source/artifact SHA-256、manifest、summary、图和 `SYNTHETIC / NOT PRODUCTION` 数据流说明；未读取 sealed、validation 或 holdout 数据。

结果：anchor source reader 32/32 state 有效；四特征 Markov box 与非线性 bridge 完整执行，但返回 `CONDITIONAL_BRIDGE_EXCEEDS_BUDGET`，`common_bias_upper_C=2.5520296005662164`，支持和 chain receipt 仍未认证。Reference reader 2/2 shape、256/256 paired score blocks 结构读取成功，状态仍是 `STRUCTURALLY_BOUND_DIAGNOSTIC_ONLY`，评分结果为 diagnostic envelope。Path reader 按有序 256 block IDs 绑定固定 TV JSON，source 1/1 有效；score reducer 保留 1 个失败 block：planned/valid/failed/abstained=`256/255/1/0`，conditional LCB `−0.9079464264292034`，因此此 fixture 没有形成正向释放。完整流：`anchor bytes -> scalar reader -> four-feature Markov box -> nonlinear target bridge`；`PP/A4P reference package -> robust score reader -> shape/block denominator`；`paired path + ordered IDs + TV bytes -> TV reader -> bounded block-risk LCB with failed block retained`。

![Pion synthetic pipeline denominators](synthetic_pipeline_e2e_20261207_v1/pipeline_denominators.png)

|验收项|本轮状态|依据/仍缺内容|
|---|---|---|
|Reader、anchor bridge、score reader 与失败分母的 CPU 合成流程|**SYNTHETIC_PIPELINE_ONLY**|上方新目录、固定 seed、source bytes、manifest、reader output 和诊断图；receipt issuer/coverage claims 均为 fixture claims|
|同源不可变生产 E/reference/anchor bytes 与 member IDs|**PRODUCTION_INPUT_REQUIRED**|真实 E-root、受信发布 digest、解盲前 RunSpec 与 role/member join 尚无来源|
|实际 chain、initial law、完整路径事件及 TV/coverage 证明|**PRODUCTION_INPUT_REQUIRED**|本轮 TV 与 anchor pseudo-gap 输入是 synthetic assumptions，未认证真实路径覆盖或依赖|
|有覆盖的 A* 分支并集或 source-bound C/R 共偏差界与独立复核|**PRODUCTION_INPUT_REQUIRED**|synthetic nonlinear bridge 超过既定预算；真实谱可行集/target bytes、A* 或 C/R proof 与外审仍缺|

三个未决生产 checkbox 保留；`physical_score=null`，Pion 仍为 `NOT_READY/UNCERTIFIED`。此演练补齐了 reader/reducer 的合成路径，但不等价于 production acceptance。该实现对应的定向 reader 回归已运行：`PYTHONPATH=. pytest -q tests/test_pion_anchor_nonlinear_bridge.py tests/test_pion_robust_score_reader.py tests/test_pion_per_block_tv_source_reader.py`，`25 passed`；本轮随后对 PR5 工作树执行 `git diff --check`，通过。复看图时发现 reducer 将 block 分母命名为 `planned_blocks/valid_blocks/...`，旧绘图映射只识别普通 `planned/valid/...` 字段，曾误画为 0/0；已增加两种 schema 名称的显式映射、按 valid/failed/abstained 正确堆叠，图现显示 256 planned、255 valid、1 failed，并刷新脚本 source hash 与 artifact hash。


### 2026-12-07 公开纯规范场 ensemble 的 S16T16 source lead

本轮核读 Nakamura 与 Schierholz 的 arXiv:2106.11369v4 HTML，来源 hash、检索字段和分母见 [locator report](public_ensemble_locator_20261207_v1/README.md)。论文报告纯 SU(3) Yang–Mills、Wilson plaquette、beta=6.0、16^4/24^4/32^4，并称 16^4 有 4000 个配置；这与冻结 Pion 目标在 gauge action、耦合、几何和数量级上相符，但只建立 metadata acquisition lead。论文讨论 bulk gradient-flow observable；未给 raw link package/locator、配置 IDs/trajectory 顺序/checksum，也不含所需的 Wilson kappa=0.14 PP-even/local-A4P-odd 数组、同源 E/reference/anchor 或 chain/initial-TV/path-coverage/target-bridge 收据。文章 HTML 对 archive、available、Zenodo、NERSC、data repository、configuration file、access to data 和 supplement 的正文查询无命中；该结论限于所读文章，不外推为全网不存在。

文字流：paper metadata -> coarse S16T16 gauge-law match -> no raw bytes or member lineage -> no Pion valence arrays / same-root receipts -> payload intake abstains。metadata screen 分母为 1/1/0/0；candidate payload intake 为 1/0/0/1；这不是生产单位，真实 planned denominator 不变。没有下载 gauge payload 或联系作者，未访问 sealed/validation/holdout。此 acquisition lead 的检索步骤标为 **COMPLETE**；E/reference/anchor、valence arrays、chain/coverage 与 A*/C-R bridge 仍为 **PRODUCTION_INPUT_REQUIRED**。Pion 仍 NOT_READY/UNCERTIFIED，physical_score=null，目标及评分合同不变。


#### 同一 4000-config 来源 lead 的早期文献交叉核对

2023 paper 引用 Nakamura 与 Schierholz 的 [2019 Lattice proceedings, arXiv:1912.03941](https://arxiv.org/html/1912.03941)，并说明 16^4/24^4 较小体积的早期结果发表于该文。2019 文本同样报告 SU(3) Yang–Mills、Wilson plaquette、beta=6.0、16^4、4000 configs，并称其为 uncorrelated。将两篇论文作为一个相关的 4000-config metadata lead 记账，不按篇数叠加为 8000，也不把它们当作独立 source families；具体成员是否完全相同尚未由 IDs/bytes 证明。该文的 arXiv HTML source hash 与 locator 查询记录见同一 [locator report](public_ensemble_locator_20261207_v1/README.md)。

2019 文本对 archive、available、Zenodo、NERSC、data repository、configuration file、access to data 和 supplement 的正文检索均无命中。“uncorrelated”是论文描述，不是 transition clock、initial law、每路径 TV/coverage proof 或冻结 Pion E/reference/anchor role/join 收据。故 candidate payload intake 仍为 planned/valid/failed/abstained=1/0/0/1，生产 denominator 不变。文字流：2019/2023 related papers -> one reported 4000-config candidate -> no raw package/IDs/path receipts -> no Pion valence or same-root source receipt -> abstain；Pion 保持 NOT_READY/UNCERTIFIED 与 physical_score=null。


### 2026-12-07 WHOT-QCD S16T16 public metadata lead

The exact public metadata lead found for this target is recorded in [the source-screen report](public_whotqcd_s16t16_lead_20261207_v1/README.md). The paper and slide deck jointly identify one related SU(3) standard-plaquette beta=6.0, `16^3x16` candidate; the slide says `350k conf.`. The paper/slide pair is one candidate, not two independent sources, and `350k` is not a verified file count or chain denominator. The current JLDG index has no matching quenched pure-gauge family, within that index's scope. This is a `COMPLETE` public-document screen and a `PRODUCTION_INPUT_REQUIRED` source intake; there was no archive locator, raw payload, IDs, licence, trajectory order, initial-law receipt, valence PP/A4P rows, or same-root E/reference/anchor join.

Diagnostic flow: `paper action/method metadata -> exact slide S16T16/350k row -> one related metadata lead -> raw package intake 1/0/0/1 -> no ordered IDs, chain receipt, kappa=0.14 arrays, or E/reference/anchor roles -> no path coverage or target bridge -> Pion remains NOT_READY/UNCERTIFIED`. The report stores source retrieval hashes, source and candidate denominators, and an explicit statement that the production denominator remains 0 because no producer plan was obtained. The separate synthetic reader/anchor/score/coverage exercise remains `SYNTHETIC_PIPELINE_ONLY`; neither result certifies production. Do not reopen sealed, validation, or holdout inputs to fill this gap.
