# Wilson loop 两个物理量的验收与待交付证据

## 当前状态与验收合同（2026-12-07，唯一有效）

**C/F 均为 `NOT_READY/UNCERTIFIED`，F 为 `GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。** 当前缺独立 C 校准源、完整匹配的生产矩阵、已校准的谱与估计量误差外包、正参考力收据及独立审阅。封存样本保持关闭。两条 lane 各用 .025 的错误概率预算，分别判定，分别记录弃权原因。[冻结合同](lane_contract_v2.json)

### 2026-12-06 reader 数值边界与测试瘦身

C reader 现在只在源数组到 binary64 的转换逐元素精确时继续；int64 中 `2^53+1` 这样的值会在 SU(3) 支持判定前触发 `ABSTAIN_C_LOOP_NUMERIC_CONVERSION`。exact-cast 拒收与普通 float64 重算各通过定点测试。这只防止输入窄化，不外包生产测量误差、校准覆盖或来源独立性。

本轮从 `tests/` 删除 19 个、共 2,430 行只覆盖非当前 v7 主门的替代 CPU estimator/fitter 测试：combined-hx、moment/Hausdorff/rational-dual、旧 joint-GLS/raw-matrix candidate、gap-overlap 与 state-count screens。其研究脚本、协议、README、图、数值表和源码快照均保留；这些替代方法目前不再有 pytest 回归保证，若将来选为主路线，接入 production reader 前须恢复最小数值/拒收测试。当前活动路径保留 source/evidence adapter、matched-matrix two-sector candidate、transfer-trace q/h/x reader、finite-T non-identifiability、ground-force bridge 与 force budget 测试；`test_wilson_f_lane_*.py` 从 36 个模块减为 17 个。

### 2026-12-07 公开来源复查与测试保留边界

本轮公开检索找到的 quenched Wilson 近邻仍是 `16^3×32, β=6.0`：历史 Shared Lattices 清单登记 149 个 Kogut 配置；另一篇论文称从 “Gauge Connection” 取得前 54 个 OSU_Q60a 配置。它们分别只给历史 metadata/source lead，没有提供可核对的当前 LFN、配置 ID、raw-byte checksum，也没有形成冻结合同所需的匹配 `N_t=16/32` 矩阵包；两条记录不据此认定为同一 lineage，也不计入 calibration 或 F 分母。[Shared Lattices](https://www.desy.de/user/projects/Lattice/SharedData.html)；[hep-lat/0108007](https://arxiv.org/pdf/hep-lat/0108007#page=17)。该筛查只表示本轮检索到的目录结果，不证明所有公开或私有位置都不存在目标数据。

另找到 Kamata 博士论文 Table 8 的一个不同近邻：纯规范 Wilson 作用量、`β=6.42` 下有 `16^3×16` 与 `32^3×32` 各 100 个配置。这个集合保持 `N_s/N_t=1`，但跨 `N_t` 时空间体积也从 `16^3` 变成 `32^3`，并且当前主合同固定 `β=6.0` 与相同 `16^3` 空间几何；论文报告的是 gradient-flow action density，不是本任务所需的 Wilson-loop `3×3` 矩阵。论文和本轮检索未提供可定位的 raw-link LFN、ordered configuration IDs、checksum 或 data repository，因此只作为可追索 producer lead，不能进入 calibration/F 分母。[论文 Table 8](https://tohoku.repo.nii.ac.jp/record/125627/files/180327-Kamata-3101-1.pdf#page=64)。若后续另立 `β=6.42` 的版本化 estimand，必须把有限空间体积变化纳入同一可覆盖集合，并重新给出物理匹配合同；不能将 aspect-ratio matching 当成同空间体积匹配。

测试清理复核未再删除 `test_wilson_c_lane_invalid_completion_mbb_pilot.py`：它验证的 worst-completion 方案不是当前 C primary reader 的放行路径，但报告生成器把该测试文件纳入 `_SOURCE_PATHS`，已发布的 pilot 又保留 source/artifact hashes；直接删测试会使历史报告无法按原流程重建。保留该测试、脚本、协议、CSV 与图文说明，待若要退役此 pilot 时一并版本化迁移 source manifest 并重建报告。其余当前 F reader / gate 测试仍覆盖不同的矩阵、分支、误差与拒收合同；静态核查没有发现可安全合并的逐字重复测试。文字诊断：`公开 metadata 近邻 -> 缺 raw IDs/checksums 与 Nt16 mate -> 不形成 C/F 分母；source-hashed pilot test -> 保留历史复现链 -> 不改 production reader`。未运行测试，C/F 和 `physical_score=null` 状态不变。

本轮再核对 [TIFR 纯规范页面](https://theory.tifr.res.in/~sgupta/ilgti/physics/0flav.php)及其[配置申请目录](https://theory.tifr.res.in/~sgupta/ilgti/physics/configs.php)：纯规范页只给热临界耦合汇总，配置目录可见集合仅为 $N_f=2,N_t=4$ staggered ensembles。两者都没有独立 quenched Wilson C calibration root、ordered `16^3×16` loop IDs，或匹配 `N_t=16/32` 的复 `3×3` 矩阵与审计包；页面虽说明可申请其他配置，本轮没有联系持有人。文字流程：`TIFR listed metadata -> action/flavor/geometry mismatch -> no raw C/F denominator -> retain NOT_READY/UNCERTIFIED`；这不是全局无数据结论。

### 2026-12-06 Astra 理论边界与最小 intake

**C 校准源。** 接受同一 target ensemble/action/kernel/Creutz 定义下、独立生成且与开发/选择/确认数据 lineage 分开的 calibration runs；文件不同或 configuration IDs 不重叠本身不证明独立。提交 parent-chain、初态/热化、RNG stream、采样权重、缺测原因和四角正均值同时覆盖收据。若 reference 区间 J 本身由随机数据产生，calibration panels 必须共用同一个 hash-pinned J；给定 J 与冻结规则后，miss 指示量须为同一 p_J 下 iid Bernoulli，confirmation 也须有同一条件失效率且独立于 calibration。仅在该条件下使用 CP 二项界，再对随机 J 积分并支付 reference 覆盖预算；不得把共享随机 J 引起的边际相关 miss 指标直接当作二项样本。若采用独立 panels 校准未来 MBB procedure 的失覆盖率，可用一个可选有限样本方案；它不是当次直接 containment 判定的必要条件。该方案把总 lane `.025` 分成 `alpha_ref=.00625`（独立参考盒漏盖概率）、`delta_cal=.00625`（二项上界失效概率）和 MBB 未包住参考盒概率上限 `.0125`；对独立完整 panel 计数 `J ⊄ H_MBB`，用单侧 exact binomial upper bound 控制后两项，零次漏盖时至少需 **404** 个独立 panel；该数只适用于这条 CP 失覆盖率校准路线，不是直接检查当次 $J\subseteq H_{MBB}$ 的通用样本量门。失败非零时按同一界重算；未过门则继续 `ABSTAIN`。这是可执行的校准设计，不是当前已有的测量或授权，也不替代真实独立来源及 review。若能证明校准与一次未见 confirmation 的整轨失覆盖指标条件可交换，可作更省面板数的备选 release-and-miss 规则：事前允许 $k$ 个校准 miss 时，联合误放行概率至多 $(k+1)/(n+1)$；在 $q_0=1/80$ 下需 $n\ge80(k+1)-1$（$k=0$ 为 79，$k=1$ 为 159）。这不是 CP 失败率上界，也不保证放行后的条件覆盖；需对可交换性、独立 reference $J$ 和一次性 confirmation 另行审阅，默认仍保留 CP/404 路线。

**共享随机父 checkpoint 的独立性检查。** 令 $M_i$ 为第 $i$ 个 calibration panel 的 miss 指示量。即使给定随机父 checkpoint $Z$ 与 pinned reference $J$ 后，各 panel 是同一 $p(Z,J)$ 下的条件 iid Bernoulli，边际上通常有 $\operatorname{Cov}(M_1,M_2\mid J)=\operatorname{Var}(p(Z,J)\mid J)>0$；不同 RNG stream、目录或不重叠 configuration IDs 不会消除此相关性。默认 CP 收据须证明校准 runs 与开发/选择/confirmation lineage 独立。若另走条件 CP，必须把 conditioning variables、其生成律与 hash、panel 的条件 iid 依据及 confirmation 的同一条件失效率一并冻结，并在同一条件事件上支付 reference 覆盖预算；条件方案通过前不能把该来源标成 independent calibration。

**CP 算术入口。** clopper_pearson_mbb_gate 以精确整数重放可选 CP 方案的两个整数输入；失败、弃权和 unresolved calibration panels 都须计入 misses。该 helper 当前未接入 production snapshot reader，且不验 panel ID、iid lineage、reference 覆盖或 review。直接路线仍单独按冻结 source 检查当次 $J\subseteq H_{MBB}$；不得把 404 panels 误写成这条路线的必要条件。

**F 绝对基态静态力。** 主估计量维持 absolute stout force。每个 $N_t=16,32$ 必须提供同一 $16^3$ spatial extents、periodic boundary、$\beta=6$ Wilson action、算符基、归一化和 source/sink convention 下的匹配物理设置及完整计划 IDs；每个计划 $(N_t,R,T,block)$ 都要有完整复 $3\times3$ $C_{ij}$、source/sink/时间约定、单位、正规化及失败分母。若无事前跨体积配对映射，分别构造 $S_{16},S_{32}$ 并按现有 $.0125/28$ 逐格分配并集覆盖；不按行号配对。主 v7 gate 要求一个同覆盖事件分别给出各裸算符的 $q/h/x$、遗漏态/正残数界、六分支 $fit-proxy$ hull、$proxy-ground$ estimator bridge 和协方差/选择误差。先在同一联合谱集合上按冻结的 log-ratio 与 $R$ 差分把 $q/h/x$ 外向传播成力单位上界，再相加；无量纲 overlap 或拟合振幅不能直接从力中扣除。$M_k$ 仅包住尚未计入的 $fit-proxy$ 和 $proxy-ground$ 余项，不能与 $q/h/x$ 重复计账。合并 $h+x$ 只作另行审阅的可选敏感度路线，不能替代当前 v7 分项主门。独立 reviewer 从原始矩阵重算后，逐 kernel 形成 $B_k=\sum_{c=1}^4(q_{kc}+h_{kc}+x_{kc})+M_k$、$L_k=L_{pair}-B_k$，要求 $F_{ref,L}=\min_k L_k=L_{pair}-\max_k B_k>0$，并通过现行 paired-min、stout interval 和 28-cell 误差预算。若各误差分项声明预算比例 $b$ 且上界 $U$，正 reference 已通过时可用同单位余量 $S_U=bL_{pair}-b\max_k B_k-U$ 判定 $U\le bF_{ref,L}$；报告 limiting kernel | $L_{pair}$ | $\max B_k$ | $F_{ref,L}$ | $U$ | $S_U$，负余量定位超支项。没有 matched spectra、共同覆盖、正下界或独立审阅时不报告基态力。**当前 coverage-v2 parser 仍要求 `valid=planned`：**任何 `failed` 或 `abstained` ID 都会弃权；虽然 receipt 以完整计划分母和 matrix IDs 验证结构，但 worst-case missingness completion 尚未接入此 reader。其逐格 alpha 账只做算术重算，`coverage_claim_replayed=False`，不等同于独立验证同时覆盖定理（详见下方 F reader 边界与缺测段）。

**公开目录边界（本轮只做 metadata 查询）。** [DESY ILDG metadata index](https://hpc.desy.de/ildg/metadata_indices/) 说明当前简单清单仅含 JLDG/LDG，并另列 [DOE Data Explorer for USQCD](https://www.osti.gov/dataexplorer/search/product-type%3ADataset/semantic%3ALattice%20QCD)；本轮 web reader 无法打开该 DOE 查询页，不能据此断言数据不存在。[JLDG 当前目录](https://www.jldg.org/ildg-data/index.html)列出 7 个 ensemble 数据集，并说明配置通过 ILDG/JLDG 服务访问；目录存在 `16^3×32` 条目不等于它满足这里的 Wilson action/β 与 matched `N_t=16/32` 需求。[历史 Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html)仍只是 `16^3×32, β=6.0`、149 configurations 的历史线索，没有直接文件 ID/checksum。另有 2002 年论文报告从 NERSC “Gauge Connection” 取得 220 个 `β=6.0, 16^3×32` quenched Wilson 组态，但只引旧 `qcd.nersc.gov`，未列 LFN、配置 ID 或 checksum；该论文确认历史参数集，不确认当前可取性或与 149-config Kogut 样本为同一 lineage（[论文原文，§IV](https://cds.cern.ch/record/563295/files/0206026.pdf#page=5)，[引文中的 NERSC archive 说明](https://arxiv.org/pdf/hep-lat/0110040#page=1)）。本地文件名盘点只看到 `data/wilson/lattice2025_16c32/Q0.pt`、`Q2.pt`、`Q8.pt`；本轮未读取 payload，因缺 manifest/ordered IDs/source hashes 而不作为 raw matrix 或校准来源收据。当前仍无可复核的 calibration root 或 matched raw matrix package；后续只核对精确公开 URL/producer package，不猜路径、不下载封存内容。

**2026-12-06 ILDG 联邦目录补查。** 之前的 JLDG facet 查询只覆盖一个数据源。现按 DESY [MDC live index](https://www-zeuthen.desy.de/ape-cgi-bin/mdc-punch.cgi?action=index) 对其当日可响应的 JLDG/LDG1/LDG2 ensemble 列表翻页，共查 629 条 regional catalog entry，逐条核对几何、胶子作用量、β 和 flavor 标记；LDG1/LDG2 有重复登记，计数未跨区去重；PUNCH/UKLFT 当时返回目录错误，未纳入。未读 configuration metadata、LFN 或 gauge payload。未见符合 `16^3×(16/32)`、quenched `N_f=0`、Wilson plaquette、`β=6.0` 的条目：三条 `qcdML/hands-on` Wilson-plaq `β=6` 示例为 `8^3×16` 且无可用生产 flavor 标记；五个不同的 `16^3×32, β=6` ensemble URI 属于 `N_f=2+1` 且采用改进胶子作用量，其中部分 URI 同时登记在 LDG1/LDG2。详见[筛查记录](ildg_federated_ensemble_screen_20261206_v1/README.md)。这是对三个响应目录的 metadata 结论，不是全网数据不存在证明；C/F 的真实来源门仍未闭合。

**2026-12-06 公开论文线索复核。** Bali–Schilling 的 [β=6.0 静态势论文](https://epub.uni-regensburg.de/40022/1/PhysRevD.46.2636.pdf)列出 `16^4` 与 `32^4` 两个体积，分别有 140 与 102 次测量（Table I），并给出拟合势 $V(R)$、基态 overlap $C(R)$、平滑次数及拟合优度（Table IV）；方法段还讨论了其自相关校正、$T$ 截断和单指数拟合。它是有限-$T$/基态力方法的参数与算法线索，但 `16^4` 与 `32^4` 的空间尺寸不同，论文所列汇总量不等于本任务需要的逐计划 $3\times3$ 复矩阵、ordered IDs 或覆盖/独立 lineage。故不把已发表势值当 C 校准 panels，也不把汇总 overlap 当 F 谱输入；该论文没有补齐当前 calibration root 或 matched-matrix package。

**2026-12-06 可联系的 C-source 线索。** Schierholz 的 [2025 QCD lambda parameter from gradient flow](https://bib-pubdb1.desy.de/record/639362/files/s10052-025-14743-4.pdf) 明确称 Wilson plaquette、\(\beta=6.0\) 的 \(16^4,24^4,32^4\) 算例各用 5,000 configurations；但文章将数值归于既有文献，并在 Data Availability Statement 写明无本文关联数据，没有给配置 LFN、ordered IDs、checksums、生成 lineage 或 calibration/confirmation 独立性。可把其 16^4 组态列为向作者/数据维护者索取原始包的 C-lane acquisition lead，不能当作当前 calibration receipt。24^4/32^4 的对称体积也不符合 F reader 冻结的同一 \(16^3\) spatial extents 与 \(N_t=16/32\) 配对条件。收到确切公开包前，不下载猜测地址或以 published summary 填门。

补查的 [Wilson-loop correlation-matrix 研究](https://arxiv.org/pdf/hep-lat/9806005)明确构造 $M\times M$ 矩阵并报告 $\beta=5.95,L/a=16,N_{meas}=600,M=4$ 与 $\beta=6.07,L/a=20,N_{meas}=780,M=4$；这些数字可作算法和样本规模线索，但它们不是冻结的 $\beta=6.0,N_t=16/32$ matched 生产输入，且 $M=4$ 汇总不能直接替代当前 $3\times3$ 谱字节。故它不构成当前 C 的独立校准 source 或 F 的谱输入。此次仍未取得逐配置复矩阵、source IDs、独立链 lineage 或覆盖收据。

**C 的精确二项校准判据。** 令 $k$ 为 $n$ 个独立完整 calibration panels 中 $J\nsubseteq H_{MBB}$ 的次数；用单侧 Clopper–Pearson 上界证明失败率不超过 $q_0=1/80$，其精确整数放行条件为
\[
160\sum_{r=0}^{k}\binom{n}{r}79^{n-r}\le80^n,
\]
否则校准失败或弃权；$k=n$ 必不通过。该式对应校准失效概率预算 $\alpha_{cal}=1/160$，不使用浮点 beta 分位数；$k=0$ 至少要求 $n=404$。校准 panel 不完整或无独立 lineage 时不从分母删除。整体 $.025$ 目标按 reference-box miss $.00625$、二项上界失效 $.00625$、真实 MBB miss 上限 $.0125$ 合并；这是无条件的 release-and-miss 界，不是条件于已放行后的误差声明。这里的独立 panel 数必须由独立运行 lineage 支持，不能从同一链抽取出的不重叠窗口直接冒称独立。

**F 的有符号 estimator bridge。** 在同一覆盖事件内定义 $\eta_k=F_k^{finite}-F^{ground}$。由共同谱集合的 $q/h/x$ 按冻结的 log-ratio 和 R 差分传播，得到 force-unit 定向修正区间 $[a_k,b_k]$；六分支 fit−proxy residual 以 $M_k\ge0$ 作对称外包；$q/h/x$ 已外包 proxy−ground 污染，故 $\eta_k\in[a_k-M_k,b_k+M_k]$，不得把同一 proxy−ground 项再计入 $M_k$。若 paired finite-force 下界为 $L_{pair,k}\le\min F_k^{finite}$，则
\[
F_{ref,L}=\min_k\{L_{pair,k}-(b_k+M_k)\}
\]
是 ground-state reference force 的保守下界；只可在 $F_{ref,L}>0$ 后计算相对误差预算。若当前 v7 receipt 只接受对称污染量 $B_k$，取 $B_k=\max(|a_k|,|b_k|)+M_k$ 并沿现有 $L_{pair,k}-B_k$ 流程，不能用错误符号把负向端点当作扣减上界；该有向路线替代对应的 q/h/x 累计项，不能与原分项重复扣减。$q/h/x$ 的 proxy−ground 外包、六分支 fit−proxy residual 与 paired interval 必须属于同一联合覆盖事件。使用 cross-product 将有理比值改写为多项式证书前，先证明公共分母严格为正；指数项则用 validated exponential interval，或证明重参数化等价，否则保留未决 $\Omega$ 子盒并弃权。此为确定性方向合同，不生成 matched spectra、覆盖概率、正参考力或独立 review。

**交付诊断。** 用一张文本表报告 `lane | source root | planned/valid/failed/abstained | coverage event/alpha | interval/bridge endpoints | reviewer | first missing item`；流程为 `independent C source → four-corner box → Creutz image J ⊆ H_MBB` 与 `matched Nt16/32 matrices → joint spectrum → q/h/x (proxy−ground) + fit−proxy residual → paired-min − B_k → positive F_ref → 28-cell budget`。理论规则已固定；收到真实来源前不新增 synthetic panels/测试，状态保持 `NOT_READY/UNCERTIFIED`。

**2026-12-06 测试精简：**删去 C-lane 多 seed runner 的单独场景生成器测试；它对 68 个场景的 seed、方向、witness 与边界控制的核验与下方集成诊断测试重复。集成测试仍执行同一 runner，并检查计划/弃权分母、候选包含、witness、报告与源码哈希；解析端点、零预算及空交集等算法负控保留。另删除 Wilson MBB 报告中只匹配 README 固定英文词组的一条断言，保留 draw 分母、区间端点、协议字段与 artifact 哈希检查。本轮未运行测试，历史报告及其生成时测试计数不改写。

### C/F 的独立复算记录（待 producer 与 reviewer 提供）

- **C 校准。** 从独立签发的 calibration root 列出计划 run、父链与 RNG stream，并逐项对照开发、选择与确认数据的 lineage。由同一总体的四角正均值同时盒重算 Creutz 像区间，记录其两个端点与 MBB hull 两端的包含余量，以及各块长的 invalid 分母。缺独立来源或同时覆盖证明时记录 C 的弃权原因。
- **F 基态力。** 总 manifest 分别绑定匹配物理设置的 $N_t=16,32$ 完整复 $3\times3$ 谱输入与各自的计划 ID。独立 reviewer 从矩阵重建同一覆盖事件上各裸算符的 $q,h,x$ 上界、每个 $(k,R)$ 六分支 fit-minus-proxy hull 及 $R=3$ 减 $R=2$ 的最坏残差。逐 kernel 记录 paired 下端、污染/估计量扣减和剩余下界，核验其最小值 $F_{\mathrm{ref},L}>0$ 后再核算百分比预算。审阅须列出所审 roots、独立性依据、不能重现的格与结论，C 的校准审阅与 F 的谱/估计量审阅分别归档。

**Astra 补充的跨 N_t 规则。** F 的 N_t=16 与 32 trajectory ID 配对不是必要条件。若无预注册的跨体积映射，分别构造同一物理 setup 下的同时谱集合 $S_{16},S_{32}$；对每个最终谱格 $c$ 预分配 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$，则并集界给出 $S_{16}\times S_{32}$ 至少 $1-(\alpha_{16,c}+\alpha_{32,c})$ 的联合覆盖，不要求两套数据独立。跨 N_t 仍须匹配 action、beta、空间几何、边界、源/算符及归一化；每个 N_t 内对两 kernel、R、t 和 block 的配对照旧。以该乘积集合与共同谱/热模型约束相交构造 F 可行域；不能按行号伪配对。

**拟合协方差与跨体积覆盖。** [two-sector candidate](f_lane_two_sector_fit_candidate.py) 使用同一个 `block_ids` 轴，把两个 $N_t$ 的矩阵按行拼成一条观测向量后估计联合协方差。生产使用这条路径须有事前冻结且能由 lineage 验证的 block 配对映射，并在每个配对单元上一起保留两体积的状态与失败记录。没有该映射时，用各体积完整计划各自估计矩阵均值。若需点拟合，可最小化 $\sum_{N_t}r_{N_t}(\theta)^\dagger W_{N_t}r_{N_t}(\theta)$，共用谱参数，冻结分体积权阵。权阵由数据决定时，将其与正则化一起纳入对应覆盖集合。抽样依赖和联合覆盖由各体积的 coverage 收据处理。当前 v7 的 coverage v2 schema 固定接收逐 $N_t$ 的集合与逐格并集账本，使用真实配对拟合的候选也按此提交。单独的跨体积 paired coverage 证明需另行接入 reader。[v7 coverage 入口](force_summary_reader.py)

### 2026-12-05 当前代码边界复核

较早章节中“联合拟合 candidate 尚待实现”的描述已经过时。当前 [two-sector candidate](f_lane_two_sector_fit_candidate.py) 从同一个 hash-bound raw `3×3 C_ij(R,t)` snapshot 联合拟合 vacuum gap $\epsilon_m$、static energies $V_n(R)$ 与 complex transition overlaps $A_{i,mn}(R)$，并给出 q/h/x 点值及可选的渐近 delta-method 区间；[three-static extension](f_lane_three_static_two_vacuum_candidate.py) 也已消费同类 snapshot 并输出绝对 stout ground-state force candidate。两者都显式标记 `certified=false`；前者的 delta-method 区间不是有限样本 coverage，后者的 inverse-Jacobian 标准误也未校准。已有 synthetic fixture 已覆盖这些候选的 CPU 接线，因此下一步不再是重复实现 raw parser、联合拟合或扩充同族 toy，而是取得并审阅开放的 matched `N_t=16/32` 生产矩阵和 source/sink convention，再校准共同谱集合、q/h/x 与 fit-to-proxy bridge。当前没有这些 bytes、coverage proof、正 `F_ref,L` 或独立 review，故 C/F 状态不变。

### 2026-12-05 Wilson 公开数据入口复核

重新追查了历史 `16^3×32, β=6.0`、149-config Kogut 数据线索。[DESY Shared Lattices](https://www.desy.de/user/projects/Lattice/SharedData.html) 自述只是历史共享清单，数据“可能可用”，并未列文件路径、configuration IDs、checksum 或直接下载入口；它不构成 source receipt。当前 [NERSC public sharing 文档](https://portal.nersc.gov/index.html) 说明匿名访问只对 owner 明确发布的 world-readable `/www` 目录开放。我实际请求通用 `/archive/home/projects/` 根目录时收到 “only www paths accepted”；本环境对旧 `qcd.nersc.gov` 与 `qcd.nersc.org` API host 的 DNS 查询也失败。当前公开检索未找到该 Kogut ensemble 的具体 `/www` URL。此结果只说明本轮没有可用的公开入口，不证明 HPSS 内不存在数据，也没有下载或读取任何 gauge/loop bytes。后续只接收精确公开 URL 或经授权 producer package；不继续猜项目目录名，也不联系数据持有人。

### 2026-12-05 理论合同核对与 intake 关闭条件

**C lane 的 source 独立性条件。** calibration chain 必须来自目标总体相同的 ensemble/action/kernel/Creutz 定义、但由独立生成的校准运行；不能用 confirmation path 调参、选投影或拟合覆盖盒。相异目录、文件名或 SHA 只能证明字节不同，不能证明随机生成律独立。需交付源 run lineage、初态/热化与配置抽样规则、四角正均值的联合覆盖证明及独立 reviewer；随后 reader 检查 `.975` simultaneous box、Creutz 映射区间包含于 MBB hull、失败率和数值精度门。缺少真实校准链时，C 仍 `NOT_READY`，不从 sealed/confirmation 样本回填。

**F lane 的 estimator bridge。** 对每个 `(kernel,R)`，从同一覆盖事件内的 `N_t=16/32` matched physical setup 和每个体积各自完整有序 block IDs、每个 `(R,T,block)` 的 `3×3` 复矩阵重做 joint spectral fit。跨 `N_t` 有两种合法覆盖路径：若研究设计事前给出真实配对映射，就按该映射构造联合集合；否则分别构造同时集合 $S_{16,c},S_{32,c}$，对每个最终谱格 $c$ 分配 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$，以并集界得到 $S_{16,c}\times S_{32,c}$ 的覆盖。后一路不要求两 ensemble 独立或共享 trajectory ID，但仍须证明它们匹配同一目标物理 setup；不得按行号伪配对。每个 `N_t` 内对 kernel、R、t 和 block 仍按真实 ID 配对。六个 fit branch 的 `fit−p` 残差先各自 simultaneous hull，再按 $R=3-2$ 组成 force model enclosure $M_k$；同一联合可行域还须给出裸 basis overlap/gap 的 `q`、thermal `h`、mixed `x` 对 `p−F_0` 的同时界。这样才可用 $B_k=\sum_c(q_{kc}+h_{kc}+x_{kc})+M_k$ 与 paired `L_pair` 构造各 kernel 的 $L_k=L_{pair}-B_k$，并检查 `F_ref,L=min_k L_k>0`。所有分支覆盖、正性、污染换算、估计量桥接和误差预算必须由一个可重放的总 manifest 绑定各 `N_t` source roots，并明确对应的配对联合事件或逐格并集界 confidence event；格式/hash 检查不证明任何物理界。独立 reviewer 必须从原始矩阵重建分支残差及 bridge，而非只复核 summary 数字。

**下一位 agent 的唯一工作是接获准的开放生产快照。** 输出文本流程 `independent C source → four-corner simultaneous positive-mean box B → outward Creutz image J=χ(B) → accept only if J⊆H_MBB plus invalid-rate/halfwidth gates` 及 `matched Nt16/32 matrices → joint spectrum → q/h/x + fit−p → paired-min → positive F_ref → 28-cell budget → decision`，逐段列 source hash、planned/valid/failed/abstained 分母、覆盖事件与 reviewer 身份声明。C 的非空交集不足以控制错误放行；必须是整个 $J$ 包含于 $H_{MBB}$。若首次缺少校准 lineage 或矩阵/coverage/review 字节，则保存首缺项和 `ABSTAIN`，停止重复 synthetic 诊断；不得把 reviewer 身份声明本身视作身份认证。

**F reader 的当前边界：** summary v7 在 immutable snapshot 中绑定 matched-matrix receipt v5、`N_t=16/32` 原始矩阵、GEVP fit-support、独立 estimator-bridge review 与 shared F-lane review；另有单独的 `frozen_plan` source role，固定两套 Nt 的完整 planned configuration IDs，并由 matrix receipt、两份 coverage receipt 和 review 交叉绑定。coverage receipt v2 必须逐项等于该冻结计划，`valid / failed / abstained` 再分割完整计划；raw matrix NPZ v3 的有序 IDs/hash/count 必须与 valid 子集一致。reader 只验证 bytes、分母和声明算术，不认证 precommit 的时间/来源权威，也不拟合谱或证明 coverage theorem。每个 kernel 的 12 个 fit variants 是 `R=2`、`R=3` 各六个势能拟合，不是 12 个力分支。逐分支输入 `d_{kRi}=u^{fit}_{kRi}-p_{kR}` 的 exact interval；对每个 `(kernel,R)` 先取六个同时覆盖分支的 hull $I_{kR}=[l_{kR},u_{kR}]$，再由 $I_{k3}-I_{k2}=[l_{k3}-u_{k2},u_{k3}-l_{k2}]$ 得 force residual 包络 $M_k$。q/h/x 只覆盖同一域内的 `p-F0`，避免把已计偏差再次塞进 $M_k$。reader 会拒绝计划 ID 被 coverage receipt 自行缩减、未计划 raw ID、branch ID/R 错配、缺行、反向区间及 source hash/root 不一致。

### 2026-12-05 F 计划分母的独立锚点与缺测边界

复核发现旧 coverage receipt 让同一文件同时声明 planned IDs 和 `failed/abstained`；因此可把一个未产出矩阵的 ID 从两处一起删掉，仍满足内部集合分割和 valid-matrix hash。本轮将新合同接入 reader：单独的 frozen-plan bytes 由调用方在采样前 pin；v5 matched-matrix receipt、v2 per-Nt coverage receipt 和 v3 scoped review 都绑定其 SHA。reader 对照每个 Nt 的 `split_id`、ensemble 与完整有序 planned-ID 列表，再验证 `planned = valid ∪ failed ∪ abstained`、互斥、valid-ID hash/count 与 raw matrix 一致。synthetic fixture 用两 Nt 各 `planned=9, valid=8, failed=1, abstained=0`；负控将 failed ID 同时从 planned 与 failed 删除，reader 拒绝。只扩展既有 snapshot-reader 测试函数，没有新测试文件/函数。该测试证明结构防止分母缩减，不认证谁在何时 pin 了计划；生产仍需独立归档/签名渠道和 reviewer 审核 precommit 来源。

若计划内矩阵缺测可能依赖观测结果，coverage 定理不能只对 valid rows 条件化。producer 须给缺测行的事前支持域，并将其最坏补全传入共同谱集合；对某个实/虚矩阵分量 $j$，若每个计划配置有已证 $M_j\in[l_j,u_j]$、共有 $n$ 个 planned 及 $m$ 个缺测，则有限计划均值至少落在
\[
\left[\frac{\sum_{i\in valid}M_{ij}+m l_j}{n},\quad
\frac{\sum_{i\in valid}M_{ij}+m u_j}{n}\right].
\]
实/虚支持界须尊重共轭关系。矩阵可行域还应与 Hermiticity/PSD 约束相交后传播到谱拟合。这个 completion hull 只处理缺测的确定性范围。当前 coverage v2 schema 要求每个计划 ID 都有有效矩阵，历史 `9/8/1/0` fixture 用于说明防止缩减分母的检查。要把支持域补全用于生产，须另行接入覆盖证明和相应 reader。目前任何缺测都保留在计划表并使 F `ABSTAIN`。[v7 计划分母检查](force_summary_reader.py)

**仍未认证：**上述 v7 验证收据结构、来源字节哈希、矩阵 NPZ 结构和精确区间算术；它不拟合原始矩阵，不证明六个分支的 simultaneous coverage、谱正性、`g-p` 输入是独立重构值、身份/独立审阅，或 `p-F0` 的物理上界。因此 `positive_force_scale_lower` 仍是条件数值，不能作生产正下界。须由独立 reviewer 从真实 matched `3×3` 矩阵逐 branch 重建四个 `(kernel,R)` 残差界，并与同一覆盖集合下的 q/h/x 及正 `F_ref` 桥接后，F 才能离开 `NOT_READY/UNCERTIFIED`。桥接 reviewer 已使用独立 source role，不覆盖所有 F route 共用的 lane-level `review_receipt`。

**v7 CPU 文字诊断（仅合成接口 fixture）：**`manifest + GEVP fit-support + NPZ(Nt16/Nt32 IDs + ordered axes + finite 3x3 re/im matrices) -> strict matched-matrix receipt with recomputed count/ID hashes -> per-kernel/per-R six-branch fit-minus-proxy hull -> R3-R2 exact enclosure -> scoped review claim -> F summary / q-h-x / paired-min gates`。结构收据分母为 `6/6/0/0`，selected fit-support 为 `36/36/0/0`，其中桥接相关两 kernel 24 行由 `R=2,3 × 3 tmin × 2 state-count` 覆盖。raw NPZ 的数值是零矩阵 synthetic schema fixture，只证明 parser/拒绝路径；没有真实谱含义。F/C 生产来源分母仍未进入，封存样本关闭。

**C reader 的实现边界：**canonical `apply_wilson_creutz_snapshot_gate` 现在同快照读取 lineage 与 `coverage_calibration_receipt`，解析四个精确正均值区间组成的 $B$，按固定顺序以外向端点计算 $J=\chi(B)$，并要求 $J\subseteq H$。覆盖下界需落在 $[.975,1]$，四角均值的下端严格为正；目前为避免未定义的失败补全，reader 要求计划配置全部有效，任一失败/弃权都拒绝。成功只表示 source hashes、JSON claim、算术和包含关系结构匹配；`LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF` 仍不认证 calibration package 独立、覆盖定理成立、reviewer 身份或清单完整。接下来只需在有授权的 C package 到位后按这个 reader intake；若需要保留失败配置，则先另行实现有先验支持域的 worst-case completion 并验证其对 $B$ 的同时覆盖。

### C · 有限 T 的 Creutz 比

1. **独立校准来源。** 交付有授权的 manifest、四角 loop bytes、固定 kernel/map、canonical arithmetic 和签发信息。逐个完整采样 run 列 action、$16^3\times16$、Wilson $\beta=6$、周期边界、初态、RNG stream、链祖先、有序 trajectory/cluster IDs、失败分母、权重及目标总体。核对独立于 D0–99、候选选择和确认数据，同时匹配其四角总体均值；把交集与 lineage 审核写成文本。即使配置 ID 无交集，共用随机祖先或复用随机数流仍须按实际联合律审查。计划内校准 run 的缺失四角按事前支撑作最坏补全；没有支撑证明或其他可审计的缺失覆盖依据，C 弃权。独立 reviewer 对签发的 calibration root 复核 lineage、目标对齐及缺失处理，并在同一份诊断表签署。
2. **覆盖与判定。** 对同配置 stout($\rho=.10$, 5 steps) 的 (3,6)、(2,5)、(3,5)、(2,6) 四个总体均值，提交覆盖概率至少 .975 的同时盒 $B$，注明支撑、采样单位、初态偏移、外向算术和覆盖定理。所有下端须严格正。令 $\chi=-\log[W(3,6)W(2,5)/(W(3,5)W(2,6))]$，由单调端点得 $J=\chi(B)$。按冻结种子作 paired circular MBB，块长 2、5、10 各 10,000 次，保留无效 draw 的最坏端点与完整分母。报告逐长度 valid/invalid、区间及总 hull $H$，并列四均值盒和 $J$。通过现有 invalid fraction ≤1% 门、端点有限、半宽 ≤.02 且 $J\subseteq H$ 才可报告。若报告且漏真值则 $B$ 必漏真均值，此界控制无条件的错误报告概率。独立校准、算术及 coverage 收据缺失时仅可报告开发结果。[C snapshot 入口](c_lane_snapshot_reader.py)

### F · 中点 R=2.5 的绝对基态离散静态力

| 待交付 | 可复核的结果 | 接受或弃权 |
|---|---|---|
| 匹配的 $N_t=16,32$ 原始谱输入 | 同 $16^3$ 空间几何、耦合、边界、格距、归一化与 operator definitions；每个计划 $(N_t,R,t,block)$ 提交完整复 $3\times3$，$R=2,3$，$t=1,\ldots,7$。source/sink 均按 identity、APE(.4,5)、spatial stout(.10,5)，记录共轭方向与端点时间。表列 IDs、缺失矩元、Hermiticity 偏差、特征值与条件数。 | 同一 $N_t$ block 的九元及 kernel/R/t 配对传播；跨 $N_t$ 可用事前映射联合 coverage，或对 $S_{16},S_{32}$ 做逐格 alpha 和不超过 $.0125/28$ 的并集界，无需独立性假设。原始 IDs、矩阵、匹配、失败状态或来源无法复核即弃权。[原矩阵诊断](f_lane_raw_matrix_snapshot_diagnostic.py) |
| 同时谱界 | 绑定 transfer trace 和 omitted-state 证明。按 $(m,n)$ 的 vacuum/static 激发定义 $q=(0,n>0)$、$h=(m>0,0)$、$x=(m>0,n>0)$ 相对基态项；对各裸算符/R 和 $T=5,6$ 给出 simultaneous 上界，列出六种窗口/态数变体与完整失败分母。 | 核对正谱/归一化、GEVP $t_0=1,t_d=2$、$t_{min}=3,4,5$ 至 7、2/3 态及遗漏谱。验证每个转移残数矩阵的 Hermitian PSD 条件；非对角元可为复数，对角的非负权重才可用于正谱污染比。要求相关四角的基态分母有严格正下界。GEVP 投影不能填充各裸算符的 overlap。只得 $h+x$ 时可收紧总额，分项 $h,x$ 仍分别需要有效界。[transfer-trace 读取](f_lane_transfer_trace_reader.py) |
| 冻结 fit 到基态的桥 | 给出联合外包 $M$，含总体矩阵、数据决定的协方差/权阵、SVD/窗口、phase、多解和选择规则。记 $g(M)$ 为冻结 fit 的力，$p(M)$ 为同道有限 T 四角 proxy。对所有可行分支外包 $g(M)-p(M)\in[a,b]$、$p(M)-F_0\in[c,d]$，报告 $[a+c,b+d]$ 或直接给 $g(M)-F_0$ 的全局外包。 | 若 $g(\widehat M)-g(M)\in[u,v]$ 同时成立，报告的 $F_0$ 外包为 $[g(\widehat M)-v-b-d,\ g(\widehat M)-u-a-c]$。列区间证书、未覆盖解和逐来源误差归属。只比最佳 fit、只界 proxy 或遗漏分支，均不能释放 $F_0=U_{0,stout}(3)-U_{0,stout}(2)$。 |
| paired-min 正参考尺度与 stout 主预算 | v7 summary 从同一 paired block IDs 的 identity/stout finite-$T$ 力，在每个 draw 先取 $m_b=\min(g_{id,b},g_{stout,b})$。$L_{pair}$ 是 block length 2/5/10 各 10,000 draws 的单侧 `.00625` 下端 hull。对每个 kernel，以四角 q/h/x 与由逐 R fit-minus-proxy 同时包络推出的 model 上界得 $B_k=\sum_{c=1}^4(q_{kc}+h_{kc}+x_{kc})+M_k$，计算 $L_k=L_{pair}-B_k$ 和 $F_{ref,L}=\min(L_{id},L_{stout})$。另保留 stout interval 自身的统计半宽，不将其下端混同于正参考尺度。 | 必须 $F_{ref,L}>0$。paired-min 统计与 stout interval 各使用 .00625；系统总 .0125，28-cell ledger 中四个 model cells 分别覆盖 identity/stout × R=2/3。v7 只检查 bridge 的区间算术和来源哈希，尚不证明 per-cell simultaneous coverage；在没有 worst-completion quantile 证明前，逐长度 MBB invalid 数须为零。按 outward 代数重放 bridge；stout 四角主预算使用 $\log(1+z)\le z$、有理数门限比较，无 tolerance。q/h/x/model 分别 ≤1.5/1.5/1/1%，系统合计 ≤5%，统计半宽 ≤5%，线性合计 ≤10%。[v7 F summary reader](force_summary_reader.py) |
| 独立审阅 | 独立 reviewer 从 owner pin 的总 manifest 重放并逐项读取其绑定的各 source roots，注明身份、独立于生产/选择的依据、所审版本、端点/谱正性、数值外包、α/失败分母、发现与签署结论。 | 摘要一致只说明字节一致。逐项收据与独立签署均通过，方可给出相应审阅结果。缺任一项维持弃权。 |

**有限-$N_t$ 的可选更紧 q/h 联合界（尚未接入 v7 主 reader）。** 在同一正 transfer-trace 谱且归一化一致时，$q_{R,6}\le q_{R,5}$、$h_{R,5}\le h_{R,6}$；不假设 mixed 项 $x$ 随时间单调。记 $Q_{R,5},H_{R,6},X_{R,T}$ 为同一 simultaneous event 上的上界，并令 $D_R=\log(1+q_{R,5}+h_{R,5}+x_{R,5})-\log(1+q_{R,6}+h_{R,6}+x_{R,6})$，则
\[
D_R\in[-\log(1+H_{R,6}+X_{R,6}),\ \log(1+Q_{R,5}+X_{R,5})],
\]
\[
D_3-D_2\in[-\log(1+H_{3,6}+X_{3,6})-\log(1+Q_{2,5}+X_{2,5}),\ \log(1+Q_{3,5}+X_{3,5})+\log(1+H_{2,6}+X_{2,6})].
\]
若未来实现并校验该 tightened route，它可在所有 q/h/x 界属于同一已覆盖事件时替代相应的 factorized propagation。当前 v7 summary/gate 接受分开的 q/h/x 上界。相关敏感度报告验证了条件公式与包络，toy cap 未通过分项或总误差门。[合成单调 q/h 敏感度报告](monotone_qh_force_budget_20261204_v1/README.md)

**共同 transfer trace 给出的可选 $h+x$ 上界。** 固定裸算符 $k$、$R$ 和 $T$，令 $G_N=Z_0(N)C_{kk}(R,T;N)$，$Y_N=h_N+x_N$。两体积若共享同一空间 transfer Hamiltonian、源/sink 时序和残数，其在同一能量零点下满足 $G_N=b(1+q+Y_N)$，其中 $b=|A_{k,00}(R)|^2e^{-V_0(R)T}>0$，$q$ 与 $N$ 无关。若所有 $m>0$ 真空态（含遗漏态）的能隙均满足 $\epsilon_m\ge\Delta_L>0$，正残数给出 $Y_{32}\le\lambda Y_{16}$，其中 $\lambda=e^{-16\Delta_L}$。因此

\[
D=1-\frac{G_{32}}{G_{16}}=\frac{Y_{16}-Y_{32}}{1+q+Y_{16}}
\ge\frac{(1-\lambda)Y_{16}}{1+q+Y_{16}}.
\]

在同一已覆盖集合内取 $q\le Q$、$D\le d$，并向上包络 $\lambda$。仅当 $0\le d<1-\lambda$ 时，以外向算术给出

\[
Y_{16}\le\frac{d(1+Q)}{1-\lambda-d},\qquad
Y_{32}\le\lambda\frac{d(1+Q)}{1-\lambda-d}.
\]

例如由同一事件上的正均值盒和归一化比 $\rho=Z_0(32)/Z_0(16)$，可取 $d=\operatorname{up}(1-\rho_L C_{kk,32,L}/C_{kk,16,U})$，其中正分母与 $b$ 的正下界须另核验。若 $d<0$，当前覆盖域与正热谱关系不相容。若分母下界不严格正，此公式不给有限上界。逐格记录 $\rho$、$\Delta_L$、$Q$ 与 $d$ 的出处及其覆盖支出，确保真空谱截断对 $\rho$ 的影响也已外包。该桥给出合并上界，$h,x$ 各自大小和静态弱重叠态的影响仍需其他谱约束。如果同一事件证实 $h,x\ge0$，该上界可保守地分别约束两项，v7 按原合同分别累计。合并后只计一次需另行审阅并接入，且仍须证明两个原有分项门。当前尚无上述生产来源及覆盖收据。[冻结的有限 $N_t$ trace](lane_contract_v2.json)

**诊断图或等价文本流程。** C 展示四角均值同时盒、Creutz 映射、MBB hull 和 `.02` 门；F 展示 matched `N_t=16/32` 的 `3×3` 谱输入、`q/h/x`+model simultaneous bounds、paired draw 内的 `min(identity,stout)`、`L_pair→B_k→F_ref,L` 桥、stout interval 与 28-cell 主预算。每图或文本表注明 source hash、split、真实/合成属性、planned/valid/failed/abstained 分母和独立 reviewer 状态；没有生产 bytes 时提供明确标注的流程文本，不用空白图冒充结果。

使用可选热项桥时，独立 reviewer 按 `(kernel,R,T)` 补一行 `Nt16/Nt32 原矩阵 roots 与各自计划分母 → 配对映射或逐 Nt 置信集合及 α → 对角均值盒、ρ、Δ_L、b 下端、Q → d、λ、分母余量 → Y16/Y32 上端 → 分项与总预算的录入位置`。从签发的各 source root 重算端点，逐格标明缺失、弃权原因或所用覆盖事件，再复核完整六分支 `fit−p` hull、paired-min 与正参考力。此表中的可选界单列为条件计算，主 v7 判定仍以其已验证的输入收据为准。

**F 的不可辨识反例（精确矩诊断）。** 在[冻结的有限 $N_t$ trace](lane_contract_v2.json) 的一个正谱子模型中，真空扇区仅取 $m=0$、$\epsilon_0=0$，故 $Z_0(N_t)=1$。两个 $N_t=16,32$ 的矩阵均为静态源扇区的正向矩。令 $P=vv^\dagger$，$v=(1,1,1)/\sqrt3$，公共激发项 $S(t)=(I_3-P)(1/20)^t$。在 $R=2$ 两模型均取 $M_2(t)=P(0.95)^t+S(t)$，唯一基态的转移本征值为 0.95。在 $R=3$ 取 $z_j=(j+1)/10$，$j=0,\ldots,8$，分别对偶数或奇数 $j$ 求和，$M_3(t)=P\sum_j {8\choose j}z_j^t/128+S(t)$。残数均正半定，八阶有限差分恒等式保证两组 $t=0,\ldots,7$ 的全部矩阵精确相同。由于 $z=e^{-E}$，$E_0(R)=-\log\max_n z_n(R)$。中点的格点力 $a_s a_t F=E_0(3)-E_0(2)$ 在偶数组为 $\log(19/18)$，奇数组为 $\log(19/16)$，相差 $\log(9/8)$。该构造只给出一般正谱假设的不可辨识反例。生产分析须报告实际热扇区、重叠及遗漏谱约束给出的可行力区间，并说明哪些证据排除了具有相同矩的另一分支。

## 历史记录（仅供审计）

<details>
<summary>展开开发诊断、条件推导及历次已过期的工作指引</summary>

## 开工单：独立 C 校准与 F 的估计量桥接

**C 校准。** 主 gate 要求 calibration source 在配置、祖先链和随机数 lineage 上独立于 D0–99、候选选择及确认样本，并且对准同一四角总体均值 estimand；分开的文件名或有间隔的 ID 不够。若共享链/配置，它只能作为另行标记的条件替代路线，须给联合依赖模型、覆盖预算与适用定理，不能声称已通过“独立校准”门。manifest 列明采样生成、链/起点、bootstrap 输入单位、有序计划 cluster IDs、四个 loop 映射及所有 planned/valid/failed/abstained 状态。按文末冻结的四角顺序、kernel、精度和重采样规则报告正值同时均值盒与三条区间 hull；校准须说明覆盖真值来自何种独立 receipt 或适用于实际 updater 的定理，并列出适用条件与不确定度。10,000 次重采样只控制重采样 Monte Carlo 数值精度，不建立原始统计覆盖。

**F 谱输入。** 将两个体积的时间长度 N_t=16、32 及各自空间几何、作用量、格距、边界、端点方向和归一化同时写入 manifest。对每个计划 (N_t,R,t,block_id) 保留一张完整 **3×3 复相关矩阵**及该 block 的状态。矩阵两端的算符指标 i、j 共用固定基底 (identity, APE, stout)。跨 N_t 必须给出物理参数匹配；有事前合法映射时按映射配对，否则分别构造 $S_{16},S_{32}$ 并按逐格 alpha 并集界传播，不要求跨体积独立性。每个 N_t 内按真实 block ID 配对 kernel、R、t。primary 使用同一覆盖事件给 q/h/x 四角同时上界；若只能证明非负 `h+x<=S_U`，允许将同一个传播后 force-unit `B_hx` 同时用于 `h<=1.5%` 与 `x<=1.0%` 两个原分项门，较严的 `1.0%` 门控制通过与否，systematic 总额只计一次 `B_hx`。这要求同一 source/joint-coverage event 确证 `h,x>=0`，不能把 `S_U` 误读为分别测得的 h/x，也不能用它给 identity stencil 造正尺度；identity bridge 仍需自己的收据。注明正 transfer trace 的适用依据、遗漏谱和 mixed sector 的控制，以及 28-cell ledger 中每项的归属。

**把有限 T 上界用到指定的 F fit。** 令 M 为全体精确 ensemble 矩阵均值及冻结拟合实际依赖的所有总体输入；若 covariance/weight、regularization/SVD cutoff、GEVP phase、拟合窗口、收敛/成功筛选或多解选择由数据决定，它们也纳入同一联合可行域，不能固定样本估计的权阵后当作已知。g(M) 为冻结谱拟合规则作用在这些总体输入上的力，p(M) 为同一谱道四角的 effective-force proxy。已有条件界约束 p(M)−F₀。若能在同一可行域上外包 g(M)−p(M)∈[a,b]、p(M)−F₀∈[c,d]，两区间的端点相加即给出 g(M)−F₀ 的系统界；样本拟合 g(M̂)−g(M) 的统计误差另计。对每个相容 M 和所有允许的拟合解、遗漏态及窗口给出全局外界；单个最佳拟合点的差不能替代该上确界。也可直接全局外包 g(M)−F₀。分别标出哪些来源进入 model-truncation 项，避免同一污染付两次。正参考尺度使用 identity stencil：同一 matched N_t=16/32 snapshot 上给 identity 统计下界 L_stat,id 和 identity-specific bridge 上界 B_id^+，取 L_id=L_stat,id−B_id^+；保留 L_id 与 primary stout 下界 L_stout 的来源，并按 reader 合同取 `f_L=min(L_id,L_stout)>0`。这不是把 identity 与 stout estimand 合并，也不要求另造独立 ensemble。f_L 与绝对误差预算共用既有 alpha ledger；用 max(|下端|,|上端|)/f_L 进入对应相对预算。

**交付。** 一张表列出各谱角的 upper bounds 和适用的同时事件、所有失败拟合、桥接宽度、正 reference 下界 `f_L`、统计/分项/总误差及门限。独立 reviewer 对同一 snapshot 核查谱正性、估计量桥接和 α 分配，给出审阅对象摘要、具体发现与结论；缺少 reviewer 身份/独立性或签署内容时保持 `ABSTAIN`。只有开发结果时，C 与 F 均只出开发诊断，ground-state force 继续标明 UNCERTIFIED。

文字流：`C 独立 calibration lineage + 四角 paired loops -> simultaneous Creutz hull`; `Nt=16/32 matched 3x3 matrices -> q/h/x joint bounds -> g(Mhat)-g(M) statistical interval + [g(M)-p(M)] + [p(M)-F0] systematic bridge -> positive f_L normalization -> independent review -> release/ABSTAIN`。

### 最近 task-scoped CPU 验证（2026-12-03）

当前 Wilson 相关 `tests/test_wilson*.py` **511 passed in 58.03 s**；Optimize 相关 `tests/test_optimize_*.py` 另一次运行 **411 passed in 124.31 s**。这是两个 task-scoped 回归，不是同一次全仓测试；2026-11-28 的全仓 **613 passed** 仅保留作历史快照。本轮未修改 Pion / PR #5，也未重跑其 suite。这些结果都是 CPU 软件/合成诊断证据，未读取 Wilson 生产测量或 sealed split，也没有 GPU/QUDA 执行。物理状态仍为 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 历史附件链接审计

本文件 156 个 Markdown links 均已可解析：当前 checkout 内的目标保持相对路径；原历史报告/决策文件已从当前 checkout 移除的 72 个链接，现固定指向 fork 中仍可达的 Git commit permalink。历史正文、数字与结论未改写；这些旧报告仍只作为其原有范围内的历史诊断，不是新的物理证据。

## 下一次执行包（C/F 主 estimand 与门限已自选）

停止同一 synthetic generator/holdout 上的 block-length、bootstrap 次数或 seed 扫描。下一步只在有 owner/reviewer 审核和授权的 calibration source package 到位后接线；完整 source hashes 只能证明字节身份，不能替代 coverage、污染或物理解释收据。

1. **C：有限-$T$ Creutz。**保持单独主点 `stout_rho0.1_n5, R=2, T=5`，按当前 map `chi=-log(W(3,6) W(2,5)/(W(3,5) W(2,6)))` 组合四个同配置 loop means；source 包绑定 manifest、loop NPZ 与 summary，明确同一 calibration split、configuration/trajectory IDs、kernel/R/T 轴、action、geometry、边界、loop normalization 和 hash。生产 snapshot wrapper 强制 canonical summary v4，并在同一 immutable snapshot 读取 manifest、loop NPZ、loop map、review receipt 与 summary；v2 只保留在 legacy diagnostic reader，不可由生产 wrapper 接受。v4 还须给逐因子 Gram/行列式相位界、polar-to-canonical stout 映射误差、四 corner loop arithmetic error、exact-dyadic mean enclosure 与 analysis/quantile arithmetic envelope，由读入器传播至四均值 box、符号分类、paired block-bootstrap endpoints 和 hull。细节、数据流图式与限制见 [`c_lane_canonical_transfer_reader_20261202_v1/README.md`](c_lane_canonical_transfer_reader_20261202_v1/README.md)。该 reader 只验证声明、绑定和算术传播，不证明 uniform bound/reviewer independence，也不认证 interval coverage。推断门保持两 lane family `alpha_C=0.025`、paired circular block bootstrap `L={2,5,10}`、每长度 10,000 draws、invalid fraction `<=1%`、hull half-width `<=0.02`；planned draw 无效时按 lower=`-inf`/upper=`+inf` 保留完整分母，任何 mean-sign ambiguous 则 abstain。还必须另交独立 Markov gap/TV 或已证明 finite-dependence envelope、coverage receipt 与 C map/sign reviewer。缺任一项就保留 C-lane `ABSTAIN`。
2. **F：绝对基态离散静态力。**主 estimand 是 `R_mid=2.5` 的 spatial-stout ground-state force，单位按合同记为 `a_s*a_t*F`；`stout-minus-identity` 只保留为共用谱下的 finite-time contamination 一致性诊断，不作为主估计量，也不从主力值中扣除 identity。最小原始输入为同一 paired calibration configurations 上 `R={2,3}`、三个 bare operator `identity / APE(alpha=0.4,n=5) / spatial stout(rho=0.10,n=5)` 的完整 `3x3` cross-correlator matrices；分别提供 `N_t=16` 与 matched `N_t=32` manifest/bytes、`t=1..7`、矩阵指标顺序、trajectory/config IDs、action/geometry/boundary 和 operator/link provenance。当前版本化 raw-matrix reader 只做 schema 检查与 GEVP projection；它没有输出经校准的 kernel-indexed `q` upper bound，也没有 physical F evaluator。下一位应先让 joint fit 从同一 snapshot 读出各 bare operator 的 ground/excited overlap，再单独形成 `q`、matched-`N_t=32` thermal `h`、mixed `x` 与 spectral-model bounds；不能把 GEVP 的单一投影态复制成三个 operator 的 q 证据。
3. **F force-level 门。**在同一 matched source package 上绑定 stout-force interval 与 identity reference-force interval；共享 block IDs 时保留 paired draws，不共享时依照真实两臂抽样律作联合传播，不能按行号伪配或假设独立。记录 reference fit 和完整 planned fit/window/family 分母；`q/h/x/model` 四项须给 simultaneous envelopes，并通过四个 stout corners 传播到 `a_s*a_t*F`；八角只用于 stout-minus-identity 对照诊断。固定系统项上限为 `1.5%/1.5%/1.0%/1.0%`、系统合计 `<=5%`、统计 half-width `<=5%`、线性合计 `<=10%`，且 reference-force simultaneous lower bound `>0`；统计/系统 family allocation 按 `evidence_adapter.py` 合同收据，不得将同源误差按独立项平方和缩小。

**图文验收物：**C 给出四 loop means 与 ratio 符号的数据流图、依赖/coverage 收据、按 `L=2/5/10` 的区间 hull 和 invalid fraction 图；F 给出 `3x3` cross-correlator eigenvalue/condition 与时间的图、按 kernel/R/Nt 分面的 `q/h/x` upper-envelope 图，以及四个 stout corners 的 absolute-force 主预算图；stout-minus-identity 若展示则另附八角诊断图。每图写明真实/合成来源、source hash、split、`planned/valid/failed/abstained` 分母和是否有独立 truth。没有获准 calibration bytes、coverage/contamination receipts、独立 reviewer 或设备授权时，不启动生产拟合/GPU、不打开 sealed/confirmation 数据；C/F 均维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-02 C-lane canonical-transfer reader 接线（合成 CPU 测试）

把原先只存在于支持界 helper 的有限精度传播接入 production snapshot wrapper：canonical 模式严格要求完整 C source map、同 snapshot 的 `loop_map` 和 `review_receipt`、summary v4，以及绑定 captured manifest/measurement/map/review bytes、kernel ID 和当前 reader/analyzer SHA-256 的有限精度声明。四个 loop 均值各自得到 `eta_c`；对 exact-dyadic outward mean box 使用 Creutz 符号的单调性，逐 draw 形成保守下/上端，再对每个 block length 求 worst-completion 线性分位数并取外包 hull。reader 同时检查观测值落在 SU(3) normalized-trace support 扩展 `[-1/2-eta_c, 1+eta_c]` 内；definite-invalid 保留计数、跨零 ambiguous 拒绝，不能让 `numpy.mean` 的消去误差决定 log-valid mask。legacy transaction bridge 仍使用 v2 只诊断 reader，production wrapper 不接受该 schema。

```mermaid
flowchart LR
  A[同一 snapshot: manifest / loop NPZ / loop map / review receipt / v4 summary] --> B[核对完整 source hashes、split、kernel、R/T 轴与 Creutz map]
  B --> C[uniform factor + loop arithmetic receipts]
  C --> D[逐角传播 eta_c 并检查 SU(3) support]
  D --> E[四个 paired means 的正值盒]
  E --> F[同一 block indices: L=2,5,10]
  F --> G[单调 signed-log 下/上界及 bootstrap hull]
  G --> H[同字节 summary 比对 -> draft-only gate]
```

合成 adapter/reader/helper 测试现为 **443 passed**（完整 `tests/test_wilson*.py`）；新增逐 draw 顶点枚举确认 signed-log endpoint quantiles 包住误差盒，并捕获/修复 helper 将 `"0.1"` 和 `True` 静默转成 float 的输入漏洞。Gram 项又收紧为更容易审计的 `||M-Q||_2 <= epsilon` 松界，定向 support helper 测试 **17 passed**。这些只证明代码分支、fail-closed 条件、字节绑定和 toy 算术；测试回执中的误差数是合成输入，非生产误差测量。当前仍缺真实 canonical-kernel uniform factor bounds、实际 loop/analysis floating-point error receipts、独立 reviewer 内容与覆盖校准。因此它没有改变 C/F lane 状态：`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`；不打开封存 split、不启动 GPU/QUDA。

### 2026-11-29 F primary estimand wording reconciliation

复核发现上一版交接句把 F 主量误写为 `stout-minus-identity`。现已按代码合同修正：`force_budget.py` 的主门与 `force_summary_reader.py` 的主预算均传播四个 stout corners 得到 **absolute stout ground-state discrete force**；identity corners 只进入 `comparison_diagnostic`，解释为 shared-spectrum consistency / finite-time contamination 对照。对应的8-corner对比预算不能替代绝对力的 q/h/x/model 门。此处是文档与现有实现的一致性修复，不产生新的物理数据、审阅或 gate pass；保持 F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

随后发现旧的 gap/overlap screen 生成器仍把 kernel difference 写成“repository selected F-lane estimand”。现将生成器与测试改为显式区分 absolute-stout primary 和 stout-minus-identity finite-time comparison diagnostic，并用同一固定 toy fixture 重新生成带来源绑定的 [scope-corrected report](f_lane_gap_overlap_force_screen_20261129_v2/README.md)。

![Wilson F absolute-force interval and contrast-bias diagnostic](f_lane_gap_overlap_force_screen_20261129_v2/conditional_force_envelope.png)

条件示例的绝对力区间为 `[0.12824, 0.26794]`，包含 toy truth `0.20`；这个 containment 只在示例 `Q_max=0.25, Delta_min=0.20` 前提下成立。3721 个确定性 `(Q_max, Delta_min)` cell 中，495 个满足 toy premise，495/495 条件区间包含真值，但这是公式敏感度网格而非 Monte Carlo coverage。stout-minus-identity 的 finite-time proxy bias 为 `0.008225`，四 corner 条件上界 `0.351933`，约为所示 `0.002` toy 预算的 `176×`；此项仅说明该 comparison proxy bound 很松，不参与当前 absolute-force 主预算。报告保留完整数据流、限制、8/8 artifact hashes 与3项源码 hashes；Wilson screen 和 Optimize D11 refreshed-report 聚焦回归合计 **11 passed**。未读取生产/sealed input，未运行 GPU/QUDA，也未改变任何物理 gate。

### 2026-11-26 F-lane 有限-$N_t$ transfer-trace snapshot reader

新增 [`f_lane_transfer_trace_reader.py`](f_lane_transfer_trace_reader.py)，让已选的有限-$N_t$ transfer-trace q/h/x 定义有一个严格的 CPU consumer：它只从同一个 `SourceByteSnapshot` 读取 manifest、fit-summary JSON 和 lane contract bytes，核对 open F calibration split、`S16T16`/Wilson-$\beta=6$、`R={2,3}`、三个 kernel 的有序语义、`T={5,6}`、`N_t={16,32}`、source/fit hashes 以及 contract 中 `two_sector_transfer_trace_qhx_v1` 和 kernel→裸基算符映射。对调用方提供的有序真空能谱、静态能谱和复 overlap pairs，它逐格计算 `q (m=0,n>0)`、`h (m>0,n=0)`、`x (m>0,n>0)`，并把完整 trace ratio 与 `1+q+h+x` 对照。没有路径二次读取、physical score 或 certification 输出。

文字流程：`同一 snapshot 的 manifest + protocol + 拟合 summary -> hash/schema/split/轴序验证 -> 按所选 transfer trace 计算 q/h/x -> 直接 trace 恒等式核对 -> diagnostic only`。确定性合成 fixture 的 captured source files 为 `3/3/0/0`，正例 `R×kernel×T×N_t` cells 为 `24/24/0/0`；ground overlap 为零的负例保留 `24/20/4/0`，全部正例 sector 非负且重构残差 `<1e-12`；生产 measurement `0/0/0/0`，F-lane certification gate `1/0/0/1`。新增 `tests/test_wilson_f_lane_transfer_trace_reader.py` **10 passed**，覆盖捕获后路径替换、封存 split、fit/protocol hashes、错 kernel 映射、错误谱序、额外 R 行、overlap 形状及零 ground-overlap 失败分母。图式数据流、公式、denominator 与边界见[synthetic reader report](f_lane_transfer_trace_reader_cpu_20261126_v1/README.md)。

此增量只消费**调用方已经拟合好的** two-sector spectrum/overlap summary，不由它本身解析原始 `C_ij(R,t)`、不估计不确定度/coverage、不生成 q/h/x simultaneous upper bound，也没有得到 matched-`N_t=32` thermal `h`、mixed `x`、truncation 或 force-unit receipt。代码库里已有独立 raw-matrix snapshot reader 和 forward static-sector joint-GLS candidate；后者只输出 q 点估计与未校准 delta-method error，不产生这里所需的 vacuum-sector `eps_m`、`A_i,mn` two-sector fit summary，其区间也不构成证据收据。因此不要重复实现 raw parser 或把既有 q candidate 当作 q/h/x fit。下一软件边界是在 reviewer 核准的 exporter 定义下，扩展现有 joint-fit candidate，从同一个 raw matrix snapshot 派生 `eps_m`、`V_n(R)`、`A_i,mn(R)` 和完整失败分母，再接到本 reader；随后用 exact/omitted-state/near-degenerate/near-singular fixtures 做 covariance/coverage 校准。生产 source/sink/time-origin convention、真实 reference、污染界、独立审阅和授权未齐之前不读 production/sealed 数据、不启动 GPU/QUDA，维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 F-lane q/h/x kernel 的线性可辨识性诊断（合成输入）

新增 [`f_lane_qhx_design_identifiability.py`](f_lane_qhx_design_identifiability.py)、[数值表、奇异值图和复现说明](f_lane_qhx_design_identifiability_20261126_v1/README.md)，并加入 [`test_wilson_f_lane_qhx_design_identifiability.py`](../../tests/test_wilson_f_lane_qhx_design_identifiability.py)。这里固定 finite-`N_t` toy 的手设能量，按五个未知修正系数构造

```text
K_mn(T,N_t) = exp[-eps_m (N_t-T) - (V_n-V_0)T]
columns = q_static_1, q_static_2, h_vacuum_1, x_mixed_1, x_mixed_2
grid = R=2,3; T=3..7; N_t=16 only, 32 only, or the paired 16+32 design
```

![有限-$N_t$ q/h/x 设计矩阵的奇异值和条件数](f_lane_qhx_design_identifiability_20261126_v1/design_singular_values.png)

对手设能量的 6 个主设计 cell，`R=2` 的单位列归一化条件数从 `N_t=16` 单独时 `9.63e3` 降到配对 `N_t=16,32` 时 `24.9`；`R=3` 从 `8.59e3` 降到 `25.9`。raw 条件数对应约 `2.24e6 → 6.71e3` 和 `1.92e6 → 6.70e3`。这说明在这组固定能量下，不同 `N_t` 的行提供了有用的列形状差异。另一面，toy 的 `N_t=32` thermal/mixed 列范数只有 `N_t=16` 的约 `1.21e-3`（约小 829 倍）；单位列归一化移除了这个绝对信号惩罚，所以不能拿 shape-only 条件数宣称生产上 h/x 可测。

附加简并压力检查显示：静态能量间隔设为 `1e-6`（`a_t E` 单位）时，配对设计仍数值满秩，但归一化条件数约 `8.71e6`；精确简并时数值秩降到 3，条件数按定义记为 null。报告记录 raw/scaled 两种 SVD 数值秩容差。测试检查了配对设计、thermal/mixed 振幅压低、精确/近简并、非法输入、欠定矩阵和输出 hash。

当前证据等级：`ran: PYTHONPATH=. PYTHONDONTWRITEBYTECODE=1 /Users/zhaodianjun/.venv/bin/pytest -q -p no:cacheprovider tests/test_wilson_f_lane_qhx_design_identifiability.py`，本次修正后的 13 项测试通过；协方差敏感度诊断加入前，Wilson 文件集合计 `135 passed`、PR #6 全仓 CPU suite `368 passed`；加入后分别为 `142 passed` 与 `375 passed`。固定能量设计 cell `6/6/0/0`，物理测量 `0/0/0/0`，认证门 `1/0/0/1`（planned/valid/failed/abstained）。这只是固定能量下的线性 kernel 几何；未使用真实谱、测量协方差、bootstrap 或 coverage，未拟合 q/h/x，也不收紧任何物理界。

**接下来实施者应做：**(1) 先由独立 reviewer 对照 Wilson exporter 确认插入时间、边界条件和 source/sink 指标，再冻结每个 `K_mn` 的生产输入定义；(2) 仅对已授权、未封存的 raw matrix snapshot 估计 block covariance，在每个 bootstrap replica 中同时做 joint fit，并报告 raw、协方差白化和按列缩放的 profile/Fisher 信息、近简并诊断及覆盖率；(3) 用现行 force/error-budget gate 反推生产 h/x 的允许上界，不从这份 toy 条件数指定阈值；(4) 若不同 `N_t` 的 thermal/mixed mode 在协方差白化后仍无法与拟合误差/力误差预算分开，则输出 abstain，并调整可执行的 `N_t,T` 设计后重新校准。继续保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读取封存 split。

### 2026-11-26 F-lane q/h/x 设计的协方差相关性敏感度（等方差合成情景）

新增 [`f_lane_qhx_covariance_stress_diagnostic.py`](f_lane_qhx_covariance_stress_diagnostic.py) 与[条件数热图/场景表](f_lane_qhx_covariance_stress_20261126_v1/README.md)。它把上一节未加权设计扩展为 `L^{-1}K`，但不拟合“生产协方差”：所有行方差固定为 1，只扫描 `R_T[i,j]=rho_T^|T_i-T_j|`（`rho_T=-0.9,-0.5,0,0.5,0.9`）以及配对 `N_t` 间 `rho_Nt=-0.9,0,0.9` 的可分离正定相关模型；不加 covariance floor 或人为正则。

![假设协方差下的 q/h/x 条件数热图](f_lane_qhx_covariance_stress_20261126_v1/covariance_condition_heatmap.png)

50 个假设场景全部数值满秩。单位列归一化的配对/单 `N_t` 条件数改善因子，在 30 个 paired 场景内为 `73.6×–2390×`。高负 `T` 相关、负 `N_t` 跨相关会使条件数明显变差，但这组 toy 的配对形状仍优于单一 `N_t`。这只说明该可分离相关结构族下的形状敏感度；单位列归一化和等方差假设仍抹去了 `N_t=32` thermal/mixed 的绝对信号衰减，也没有用相关系数的测量来源支持任何一个场景。

测试覆盖 `Sigma=I` 时回到原始设计、协方差对称/正定、非对称/奇异/非正定矩阵 fail closed、完整 50 格分母以及报告/source/artifact hashes。`ran: PYTHONPATH=. PYTHONDONTWRITEBYTECODE=1 /Users/zhaodianjun/.venv/bin/pytest -q -p no:cacheprovider tests/test_wilson_f_lane_qhx_covariance_stress.py`：7 项通过；假设协方差格点 `50/50/0/0`，物理测量 `0/0/0/0`，认证门 `1/0/0/1`。本报告没有 joint fit、bootstrap、coverage、q/h/x interval 或 force bound。

**接续工作：**唯一能把本敏感度升级为统计判断的数据仍是同一 immutable raw-matrix snapshot 的实测 block covariance。接线时需用完整实/虚矩阵元素和跨时间 covariance 白化 residual；若有效 block 数不足导致 covariance 奇异，不能套用本报告的 correlation matrix，也不能未审阅就加 floor；应保留失败分母并 abstain，或由独立统计 reviewer 先定正则化与覆盖校准规则。之后再将每个 replicate 的 joint spectral fit、裸 kernel overlap/gap、coverage intervals 传给 q-bound reader，最后根据现行 force-unit budget 决定允许的 `h/x` 上界。继续保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读取封存 split。

### 2026-11-26 F-lane kernel-indexed q 对象已选定为裸 smearing 基算符

我把之前留下的“kernel-indexed q 到底对应裸 basis overlap 还是 GEVP composite overlap”定为一个可执行方法默认值：`q_k(R,T)` 对应产生该 kernel correlator 的**裸 smearing 基算符**。原因是合同中的 force q cells 按 stout / identity kernel 分行；每个 q 必须与同一 kernel 的相关函数和 force corner 一一对应。一次 GEVP 求出的线性组合是另一个复合算符，不能复制成各 kernel 的 q。GEVP 仍可用于状态识别、joint-fit 初始化和截断敏感度检查。

| kernel ID | joint `C_ij` fit 的 basis operator ID | q cell 用途 |
|---|---|---|
| `identity` | `identity` | force candidate/reference 比较 |
| `ape_alpha0.4_n5` | `APE` | 描述性对照，不计入 force systematic family |
| `spatial_stout_rho0.10_n5` | `stout` | force candidate/reference 比较 |

精确定义写入 [`lane_contract_v2.json`](lane_contract_v2.json)：

```text
C_ij(R,t) = Σ_n Z_ni(R) Z*_nj(R) exp[-E_n(R)t]
ratio_upper[n] bounds |Z_nk(R)/Z_0k(R)|²
q_k(R,T) = Σ_(n>0) |Z_nk(R)/Z_0k(R)|² exp[-(E_n(R)-E_0(R))T]
```

这里的 ratio 上界来自**对同一 R 的整张 3×3 cross-correlator 矩阵做联合谱拟合**，不是从三个对角数组拼出矩阵。选择裸 basis 定义把 kernel-indexed observable、overlap ratio 和 force q corner 接在一起；[GEVP 方法原文](https://arxiv.org/abs/0902.1265)说明 GEVP 本身构造输入插值算符的线性组合，因此 bare operator 与 GEVP composite 的 overlap 对象不能混称。方法选择是我的研究默认值，仍需要独立 reviewer 审核本任务的算符与正谱约定，不能当作生产授权或认证。

新增 [`q_cell_semantics_diagnostic.py`](q_cell_semantics_diagnostic.py) 与[图文 toy 报告](../../results/wilson_loop/q_cell_semantics_diagnostic_20261126_v1/README.md)。确定性四态 toy 在 `T=5` 的 identity / APE / stout bare q 分别为 `0.407 / 0.288 / 0.988`，`T=6` 为 `0.319 / 0.215 / 0.774`；同一 toy 的 `td=2` GEVP-composite q 是 `8.882 / 7.711`。这个差距说明若不写明 overlap 对象，同一个谱会产生不可互换的 q；它**不**说明真实 GEVP 更差，也不决定生产污染大小。图显示了对象映射，纵轴为对数尺度。

![裸 basis 与 GEVP composite q 的对象差异](../../results/wilson_loop/q_cell_semantics_diagnostic_20261126_v1/q_bare_basis_vs_gevp.png)

reader 的 fit input schema 已升为 `wilson-f-bare-basis-overlap-support-v2`：必须显式给 `overlap_definition_id`，并对每个 variant 核验 `kernel_id → basis_operator_id`；旧 v1 或错误映射会 abstain。聚焦合同/reader 测试 **27 passed**；把 force-snapshot 集成夹具同步到 v2 后，Wilson 全集 **112 passed**、PR #6 当前 checkout 全仓 CPU suite **345 passed**。报告分母为 selected bare operator×T `4/4/0/0`、描述性 APE `2/2/0/0`、独立 GEVP composite diagnostic `2/2/0/0`、物理测量 `0/0/0/0`、认证门 `1/0/0/1`（planned/valid/failed/abstained）。

这也补充了 LatticeArena 的通用扩展方向：矩阵 schema 除 shape 外应绑定有序语义轴、operator/object ID、单位和转换来源；共享设计建议见 [`framework_extensibility.md`](../../doc/framework_extensibility.md#extension-point-semantic-array-axes-and-derived-objects)。当前 reader 仍是 task-specific 校验，不宣称已有通用 typed-array runtime。

**仍未完成：**该默认值要经独立 physics review；需要受审的 raw cross-correlator exporter 和同一 snapshot 的 `C_ij` bytes、joint finite-`N_t` 2/3-state fit、平方 overlap/gap 的 simultaneous one-sided coverage、遗漏态/近简并与近零 `Z_0` 的敏感度、matched-`N_t=32` thermal `h`、mixed-sector `x` 的生产上界、谱截断以及 force/reference paired intervals。有限-$N_t$ 的 q/h/x sector 对应现已有下方的数据-free 方法提案，但其 source/sink 时序仍须 reviewer 与 exporter 核对，不能替代这些输入。玩具数值不能填 receipt。旧版报告中“mapping unresolved”是当时状态快照，现由本节的 method default 取代；其数据-free/uncertified 限制仍有效。继续保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不打开封存数据、不启动 GPU/QUDA。

### 2026-11-26 F-lane 有限-$N_t$ transfer trace → q/h/x 方法提案

有限温 Wilson loop 的 transfer-matrix 表示含真空 sector 与静态源 sector 的迹；原引用更正为 [Donnellan et al., arXiv:1012.3037 v3, §2.1, Eqs. 2.5–2.6](https://arxiv.org/html/1012.3037)。Eq. 2.5 是有限-$N_t$ trace，分子中指数分别含 $N_t-T/a-2$ 和 $T/a-2$；这是该文 HYP source/sink 算符跨三个时间片的约定。Eq. 2.6 才是 $N_t\to\infty$ 的静态源谱和重叠平方。此结构支持两 sector 的方法动机，但不能未经映射直接当成本仓 exporter 的 q/h/x 公式。基于这个结构，本轮把 F contract 的 q/h/x 解释写为**可证伪的方法默认值**，不是生产谱模型：

```text
C_ij(R,T;N_t) = Z0(N_t)^-1 Σ_(m,n) exp[-eps_m (N_t-T)]
                exp[-V_n(R)T] A_i,mn(R) A*_j,mn(R)
Z0(N_t) = Σ_m exp[-eps_m N_t]
q: m=0, n>0       h: m>0, n=0       x: m>0, n>0
C_kk / C_kk^(0,0) = 1 + q_k + h_k + x_k
delta_log = log(1 + q_k + h_k + x_k)
```

在此拆分下，`q` 是真空基态传播到静态源激发态的正向污染，`h` 是补时间长度 $N_t-T$ 上的真空激发，`x` 同时激发两 sector。分母的 $Z_0(N_t)$ 在相对基态贡献中约去。该映射是从文献 trace 结构推导出的**推断**；有限-$N_t$ HYP 公式中的两个 `−2` 时间偏移可吸收到状态相关 amplitude 的条件是 source/sink 时间定义、边界条件和矩阵元因子化都与 exporter 一致。此点没有被 toy 代数检验。生产前必须对照原始 [论文 §2.1](https://arxiv.org/html/1012.3037#S2) 核验 exporter 的 source/sink 时间、周期 trace/归一化、`C_ij` 指标与能量基准；若不能映射，就改用与 exporter 完全相同的有限-$N_t$ 指数后重做 q/h/x reader 和图。

[`lane_contract_v2.json`](lane_contract_v2.json) 现登记 `two_sector_transfer_trace_qhx_v1`、分 sector 的 q/h/x 定义、正谱与端点假设，并标 `PROPOSED_TRACE_INTERPRETATION_REQUIRES_INDEPENDENT_REVIEW`。新增 [`f_lane_finite_nt_trace_diagnostic.py`](f_lane_finite_nt_trace_diagnostic.py) 和[图文诊断](f_lane_finite_nt_trace_diagnostic_20261126_v1/README.md)：有限态 toy 用 $R=2,3$、identity/APE/stout、$N_t=16,32$、$T=3…7$；20 个 $3\times3$ 矩阵均 Hermitian PSD，60/60 个算符格满足 `1+q+h+x` 重构，最大残差 $4.44\times10^{-16}$。图示固定 stout 算符时 `q` 不随 $N_t$ 变，而 `h/x` 在较大 $N_t$ 下按补时间指数下降；这只检查代数结构，不能证明真实热污染会如此小或满足当前误差预算。

**2026-12-03 归属/端点复核：**旧 v1 报告的作者署名和适用范围已由 [`f_lane_finite_nt_trace_diagnostic_20261203_v1/README.md`](f_lane_finite_nt_trace_diagnostic_20261203_v1/README.md) 更正为 Donnellan et al. arXiv v3；原论文 Eq. 2.5 是跨三个时间片 HYP 算符的有限-$N_t$ trace，含 `T/a−2` 与 `N_t−T/a−2`，Eq. 2.6 才取 $N_t\to\infty$。当前简化 toy 将固定状态因子收入 overlap，但只在 exporter 的真实 source/sink 时序和矩阵元因子化经审阅后才可视为重参数化；未映射前不能接生产 reader。旧 v1 保留为历史快照，不作为该归属的当前引用。

示例数值（手设 toy，非测量）为 $R=2,T=5,$ stout：`q=0.0503607`；$N_t=16$ 时 `h=0.0143545, x=2.51899e-4`，$N_t=32$ 时 `h=1.73193e-5, x=3.03925e-7`。相应 `delta_log` 从 `0.0629439` 变成 `0.0491504`；图中 log 纵轴与 CSV 同目录记录所有格点。残差小仅表示用同一个手设有限谱生成并重构同一对象。

**接下来给实现者/reviewer 的工作顺序：**(1) 对照真实 Wilson-loop exporter 核验时间方向、source/sink insertion offset、边界 trace/归一化和 `C_ij` 指标顺序；如果 endpoint 不能因子化，修改 sector decomposition 后重做纯 toy 代数测试。(2) 在同一 immutable source snapshot 上导出非对角 `C_ij`，先对 synthetic exact two/three-state 和近简并反例做 covariance-aware fit 与 q/h/x reconstruction，再做遗漏态/近零 overlap 覆盖校准。(3) 只有 exporter/谱拟合经独立 review 后，才能生成真实 matched-$N_t=32$ thermal、mixed-sector、truncation 与 force-unit simultaneous receipts。物理 measurement 分母仍 `0/0/0/0`，认证门 `1/0/0/1`；维持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED` 和 `physical_score=null`。

### 2026-11-26 本 checkout 回归核验

新增 raw-matrix snapshot projection reader 后，当前 PR #6 worktree 的完整 Wilson 测试文件集 `tests/test_wilson*.py` 为 **111 passed**，截至本次 Optimize reader 增量后的完整 repository CPU suite 为 **344 passed**（2026-11-26）。Wilson 测试覆盖 lane contract、force-budget propagation、Markov 支持界、finite-`N_t` 代数、toy/randomized fixtures、C/F task adapter 的默认 source-byte fail-closed 行为，以及 GEVP 截断、overlap 对象和 raw-matrix snapshot 投影诊断；只确认软件和指定 toy 公式，不提供 C/F measurement、独立 q/h/x/GEVP/thermal receipt 或 coverage/calibration 证据。新 reader 使用同一 immutable `SourceByteSnapshot`，并在 `numpy.load` 前做 NPZ 资源预检；它只从 synthetic cross-correlator 生成投影 correlator，不做谱拟合、不产出 q 区间，也未接入物理 gate。Wilson adapter 默认要求 source root 与显式路径 map，source bytes 匹配后最多将 gate 推进到 draft；它仍未接入实际生产 RunSpec/source reader。PR #5 的共享 [`core/evidence.py` metadata contract](https://github.com/Greyyy-HJC/LatticeArena/blob/c7a4c9b2c8858d1fdf3499966a2223c45427bbc6/core/evidence.py)包含单 envelope 和 multi-envelope bundle gate；PR #5 的 Pion adapter/诊断另行保留。字节一致不认证真实来源、reviewer 独立性或物理内容。2026-11-26 查询 GitHub 时 PR #6 为 OPEN、`MERGEABLE/CLEAN`，未报告 checks；这只是当时状态。现有图文分析和 lane-specific 未决项如下文，仍保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 F-lane raw cross-correlator snapshot → GEVP 投影诊断

新增 [`f_lane_raw_matrix_snapshot_diagnostic.py`](f_lane_raw_matrix_snapshot_diagnostic.py) 与[图文报告](f_lane_raw_matrix_snapshot_diagnostic_20261126_v1/README.md)。**本段已按 schema 复核更正：**早期草稿把 3 个 basis operators 又重复放进外层 kernel 维，造成 6 个重复的 operator×R 投影；当前输入是一张 3×3 交叉相关矩阵 / R，`correlator_matrices` 的精确 shape 为 `[block, R, t, sink_operator, source_operator]`，三个有序基为 `identity / APE / spatial stout`。每个 R 独立用 ensemble mean 的 `C(t0=1), C(td=2)` 解一次 principal GEVP，以 `v†C(t0)v=1` 归一化，再用该固定向量投影各 block 的 `C_ij(R,t)`。reader 绑定同一 `SourceByteSnapshot` 的 manifest 与 NPZ，检查 captured-byte digest、calibration split、manifest/NPZ hash、精确 operator-basis/R/time 顺序、矩阵 shape/dtype/有限性/Hermiticity，并在 `numpy.load` 前调用 `core.npz_safety.validate_npz_payload`。流程为：`captured manifest+NPZ -> schema/hash/split/axis/资源检查 -> 每个 R 的 mean C(t0),C(td) -> 固定 GEVP -> block projection -> CSV/图`。

![两种 R 的合成 projected correlator 与 block 描述带](f_lane_raw_matrix_snapshot_diagnostic_20261126_v1/projected_correlators.png)

图中 24 个四态 forward-spectrum synthetic blocks 各生成两个 R 的 `t=1..7` 投影曲线；阴影是确定性 toy 的 10–90% block spread，只作描述，**不是置信区间或独立性证据**。更正后分母 planned/valid/failed/abstained：source files `2/2/0/0`；R projection `2/2/0/0`；R×time values `14/14/0/0`；物理 q/interval/certification `1/0/0/1`。物理 measurement/spectrum 输入为 `0/0/0/0`。报告同时记录 `physical_score=null`、`GROUND_STATE_FORCE_UNCERTIFIED`。聚焦测试 **11 passed**，Wilson 测试全集 **111 passed**，截至 Optimize reader 增量后的全仓 CPU suite **344 passed**（2026-11-26）。

本段报告生成时的缺口是：repo 没有 raw cross-correlator exporter，现存各 kernel 的对角 Wilson-loop 序列不能推回缺失的非对角 `C_ij`；manifest 要求 exporter 实际测量并固定 sink/source 指标及 smearing basis，不能复制对角元素。关于 q cell 对象的语义已由上方 2026-11-26 更新选定为裸 basis overlap；raw matrix reader 仍不拟合 state overlaps/gaps、不传播 paired interval、不处理有限-`N_t` backward/thermal `h`、mixed `x`、谱模型误差或 force/reference uncertainty。该 synthetic reader 只验证 schema、hash/split fail-closed 和线性代数，不估计生产污染或接入 gate。

**接续次序：**先由独立 reviewer 审 `C_ij` 定义、cross-term 生产测量与 `td` 候选，再开发有统计协方差的 GEVP/state-overlap fit 和成对 interval reducer；coverage 至少覆盖 exact three-state recovery、omitted-state bias、近简并/近奇异矩阵、finite-`N_t` 双向谱、small `Z_0(v)`、bootstrap 与覆盖率。随后才把真实同 snapshot raw matrix/fit receipts 接入 q-bound reader；仍须另有 matched-`N_t=32` thermal、mixed-sector、spectral truncation、reference-force 下界、独立 coverage/review 与数据授权。完成这些以前维持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读封存 split、不启动 GPU/QUDA。

### 2026-11-25 当前接手：C/F 方法默认已提出，独立证据和认证门仍未完成

用户已选择保留两个不同 estimand：有限-$T$ Creutz 和基态离散静态力；随后要求执行者自行提出剩余规则。建议默认值已登记在 [`lane_contract_v2.json`](lane_contract_v2.json) 的 `selected_protocol` 与 `common` / `lanes` 草案映射中，状态仍为 `DRAFT_NOT_READY` / `METHOD_DEFAULTS_SELECTED_EVIDENCE_NOT_READY`。本次完成数据-free 映射，并在[结构检查器 v9](../../results/wilson_loop/lane_contract_diagnostic_20261125_v9/README.md)列出当前剩余字段；这不等于独立审阅、生产数据授权或物理认证。下方早期“等待选择 R/T/kernel/阈值”的说法由本节替代。

### 2026-11-25 F-lane q/h/x 到力级误差预算的传播已补齐（纯代数）

此前合同把 `q/h/x` 的 `1.5%/1.5%/1.0%` 与力级系统误差预算写在相邻字段，但没有明确这些百分数是逐 loop corner 上限，还是完成 stencil 传播后的力级上限。这个区别会改变结论。新 helper [`force_budget.py`](force_budget.py) 对两种 kernel、`R=2,3`、`t,t+1` 的 8 个带符号 loop corner 使用

```text
delta_k(R,t) = log(1 + q_k + h_k + x_k)
|Delta_R Delta_t delta_candidate - Delta_R Delta_t delta_reference|
  <= sum_over_8_corners delta_corner
  <= sum_corner log(1+q) + sum_corner log(1+h) + sum_corner log(1+x).
```

因此将 `1.5%/1.5%/1.0%` 明确解释为**相对正 reference-force 同时下界的、传播后的 q/h/x 力级预算**。若某个分量在 8 个 corner 都用同一 raw bound `c`，要满足分量预算 `epsilon`，输入必须满足 `c <= expm1(epsilon*f_L/8)`，其中 `f_L` 是独立统计下界；不得把力级百分数直接填成每个 loop 的 q/h/x raw bound。

[图文诊断](../../results/wilson_loop/force_budget_propagation_cpu_20261125_v1/README.md)扫描 50 个纯公式 `f_L` 情景，分母 `50/50/0/0`。在仅用于演示的 `f_L=1` 下，若误把每个 corner 的 raw bound 设为 `q=h=0.015`、`x=0.01`，传播后分量力界分别为 `0.1191`、`0.1191`、`0.0796` 倍 `f_L`，不是目标 `0.015/0.015/0.01`；加上 `1%` 模型截断和 `5%` 统计半宽后，保守总上界为 `0.3778 f_L`，高于 `10%` 门。按力级预算反解时，`f_L=1` 对应 raw corner 上限为 `q=h=0.00187676`、`x=0.00125078`。这些是假设算术，不是 Wilson 输入。合同与 `empty_contract()` 已同步写明 8-corner 布局和反解公式；专测 `29 passed`。

该检查不补出 `q/h/x`、正 reference-force 下界、谱模型截断或统计覆盖收据；物理证据分母仍为 `1/0/0/1`，Lane F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。新模块及合同定向测试为 **29 passed**，当前 `tests/test_wilson*.py` 全集 **62 passed**。下一步只能用独立 receipts 填入逐 kernel/R/time 的 raw envelopes，经该传播器生成 force-unit bounds，再由 reviewer 核查谱假设与数据来源。

### 2026-11-25 C-lane historical Markov support screen（已由 SU(3) sharp-support 修正取代）

[旧版图文敏感度报告](../../results/wilson_loop/c_lane_markov_support_bound_20261125_v3/README.md)记录了一个 support-only 条件路线，但该版把 `ReTr(U_loop)/3` 的支持误写为 `[-1/3,1]`，所以对应的有限样本界、覆盖数与样本量不能作为物理 SU(3) 结论。正确 sharp support 是 `[-1/2,1]`，后续已在 2026-11-30 更正段和 `c_lane_markov_support_bound_20261130_v1` 中重算；旧 v3 仅保留为历史窄 toy screen。

即使是更正后的路线，也依赖 saved-configuration Markov chain 的齐次性、唯一平稳分布、伪谱隙正下界、正确 `[-1/2,1]` support、正均值与相应独立 review；HMC trajectory 间隔、经验自相关时间与 bootstrap draw 数都不能代替这些收据。后续更正报告用真实宽度 `3/2` 的 affine map，96 个纯公式 scenario 仍为 planned/valid/failed/abstained=`96/7/0/89`，valid 仅表示假设下数学区间达到精度，并非数据结果；最乐观 support-only 规划为达到 `.02` half-width 需要 279,574 个 saved states。旧 v3 的样本数不得引用。两版均未读取 loops 或其他 split，也没有生产 `gamma_ps`、stationarity/burn-in TV 或 coverage receipt。该路线不替换主 MBB 方案；若后续有独立 gap receipt，再评估真方差上界或 nonstationary-TV 版本。

文字流程：`normalized bounded loop traces + saved-chain gamma_ps receipt -> four simultaneous mean boxes -> positivity check -> monotone Creutz interval -> 0.02 precision gate or ABSTAIN`。来源：[Paulin corrected arXiv v5](https://arxiv.org/html/1212.2015v5)。

实现回归：[Markov support-bound 单元测试](../../tests/test_wilson_c_lane_markov_bound.py)加当前 lane-contract 测试共 **26 passed**；图文报告的 hash 清单 **6/6 匹配**。这些检查覆盖公式、支撑域映射、对数传播、非正下界弃权和 no-data 报告身份，不检验实际链的 gap 或区间覆盖。

### 2026-11-25：C/F canonical mapping 与误差合同审计

`empty_contract()` 现在把已选的 C/F primary、显式四角 stencil、alpha allocation、精度目标或相对精度提案和谱计划映入 canonical `common` / `lanes`。proposal action/source descriptors 以 `_proposed` 标识；split、paired-block、独立 review、q/h/x、传播后的力误差和实际数据 receipt 仍为 null。检查器结果是 C lane `planned/valid/failed/abstained=1/0/1/0`、F lane `1/0/1/0`；C 留 3 个结构缺项，F 留 26 个，精确原因见 v9 JSON/README。另有 5 个物理运行阶段均 abstain (`5/0/0/5`)。完整的 8-fixture 结构表与分母为 `16/7/9/0`；没有新增 Wilson measurement。

审计发现并修正一个合同缺口：旧 F validator 要求 `finite_a` / `finite_volume` bounds，却漏掉用户选定的 `spectral_model_truncation` force-level bound。当前 primary 是固定格距、固定体积下的无量纲 lattice force `a_s a_t F`，连续极限和无限体积极限不属于它的 estimand；因此 schema 不应把这两种外推误差强制塞进当前预算。validator 现要求四个与选定 `5%` systematic budget 一致的 force-unit 项：excited-state、finite-$T$ thermal、mixed-sector、spectral-model truncation；24 个 q/h/x 输入 cell 和 4 个 model cell 仍按总计 28 个校准单元做 family-wise 分配。只有以后声明 continuum 或 thermodynamic estimand 时才另加相应外推界。因 primary 输出保持格点无量纲，合同明确允许不提供物理 $a_s,a_t$ 转换；若以后改为物理单位输出，则必须重新要求 spacing 及单位收据。

这轮只核对了合同/检查器结构，不是独立 reviewer 的物理签署。v9 中 synthetic C+F fixture 可达 `CONTRACT_COMPLETE_REQUIRES_HUMAN_REVIEW`，但真实 C/F lane 仍是 `NOT_READY`，`physical_score=null`，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`。图文报告区分 proposed caps 与 measured force bounds，不把 1.5%/1%/5%/10% 设计门伪装成数据。

- **共同设计：**16⁴、Wilson β=6、周期边界、`N_t=16`；提议 stout `rho=0.10,n=5` 为候选核，APE `alpha=0.4,n=5` 仅作弱场匹配描述对照，不声称非微扰 smear radius 等价。两个 co-primary lanes 在总 family-wise error probability `alpha=0.05` 下各分配 `0.025`；C lane 用双侧区间，F lane 再把统计 `0.0125` 分给双侧力差区间与单侧正 reference-force 下界、另 `0.0125` 给 systematics family。10,000 circular block-bootstrap draws，主 block length 5、敏感度 2/10，区间取 block-length hull。若任一必需 loop mean 无效则该 draw 无效；无效比例 `>1%` 或精度不达标即 abstain。
- **Lane C：**primary 提案为绝对有限时 `chi_stout(R=2,T=5)`，公式 `-[log Wbar(3,6)+log Wbar(2,5)-log Wbar(3,5)-log Wbar(2,6)]`；先对同一 paired configurations 求四个 loop means，再对正均值取 log；无量纲 half-width 目标 `0.02`。[`C-lane development preflight`](c_lane_open_development_diagnostic_20261125_v1/README.md)只重算已打开的 D0–99：点值 `0.10443172`，30,000/30,000 bootstrap draws 有效，L=2/5/10 区间 hull `[0.09531340,0.11350806]`、half-width `0.00909733`，通过数值 precision/invalid-draw preflight。报告附区间图、输入身份与文字数据流；同一 D0–99 已用于开发，故这不是独立 coverage calibration、confirmation、plateau 或 ground-state 证据，bootstrap 覆盖率也未建立。
- **Lane F：**primary 提案为 `R_mid=2.5` 的 stout-minus-identity ground-state force，`[U0_stout(3)-U0_stout(2)]-[U0_identity(3)-U0_identity(2)]`，单位 `a_s a_t F`。谱方案为 3×3 GEVP（identity/APE/stout，`R=2,3`，`t0=1,td=2`，窗口 `[3,7]`、`tmin=3,4,5`、2/3-state checks）并要求 matched `N_t=32` 热污染证据。相对正 reference-force simultaneous lower bound，提出 `q≤1.5%`、热污染 `h≤1.5%`、混合 `x≤1%`、谱模型截断 `≤1%`，systematic sum `≤5%`，statistical half-width `≤5%`，linear total `≤10%`；24 个 q/h/x 与 4 个模型项共 28 个 family-wise cells。全部独立谱/污染 receipts、reference 下界、common action/source/split hashes 和 physics review 仍为 null，因此 `GROUND_STATE_FORCE_UNCERTIFIED`。

**kernel 身份交叉核验（开发包层面已闭合，生产门仍开）：**合同 canonical ID `spatial_stout_rho0.10_n5` 与 D0–99 preflight 的显示名 `stout_rho0.1_n5` 通过结构化描述交叉核验为同一开发算符：`kind=stout, rho=0.1, steps=5, spatial links`。开发 protocol 明确记录参数；其 pinned `stout.py` / `kernels.py` SHA-256 与 Git 中的源代码 blob 一致；实现把 `name` 仅作为允许的 metadata，不用于运算分派。逐项证据、源码空间约定与限制见[身份交叉核验](../../results/wilson_loop/kernel_identity_crosswalk_20261125_v1/README.md)。这只解除历史 D0–99 preflight 的命名歧义；缺少独立 production-link/source/action receipt、confirmation 数据与 physics review，所以合同 operator/comparison gate 仍 abstain，状态仍为 `DRAFT_NOT_READY`、`physical_score=null`。APE `alpha=0.4` 与 stout `rho=0.1` 仍只是弱场首阶配对，不代表非微扰 smear-radius 等价。

**已完成但只支持方法/接口的诊断：**[`lane_contract_diagnostic_20261125_v8`](../../results/wilson_loop/lane_contract_diagnostic_20261125_v8/README.md)把 16 个结构 fixture（planned/valid/failed/abstained `16/7/9/0`）与五个物理阶段 abstain（`5/0/0/5`）分开，图文说明哪些字段缺失；[`finite_nt_randomized_stress_20261123_v1`](../../results/wilson_loop/finite_nt_randomized_stress_20261123_v1/README.md)在 4,000 个合成正谱样本上核对有限-$N_t$ 四点恒等式/包络，最大代数残差 `3.20e-14`，不代表物理污染覆盖；[`reference_window_open_development_20261125_v1`](reference_window_open_development_20261125_v1/README.md)归档 D0–99 的 A/B point-max `2.0965` 与 C centered/uncentered joint-q95 `2.7408/4.0844` 对照候选阈值 2.5，但阈值未校准且原 runner 未归档，所以不能冻结 reference 规则。

**新增覆盖率压力诊断（2026-11-25；合成方法校准，不是物理证据）：**[`c_lane_block_bootstrap_coverage_stress_20261125_v3`](../../results/wilson_loop/c_lane_block_bootstrap_coverage_stress_20261125_v3/README.md)用已知真值的四变量 lognormal AR(1) loops，扫描 adjacent-configuration `rho=0,0.3,0.6,0.8,0.9` 和 log-loop SD `0.10/0.35`；每个 `(rho,SD)` cell 有 240 个独立数据集、每个 L 有 800 draws，共 2,400 datasets，图给出覆盖率 Wilson MC intervals 与 median half-width。现行 L=2/5/10 hull 在 `rho=0.8/0.9` 的经验覆盖率分别为 `0.863/0.779`（SD 0.10；95% MC intervals `[0.813,0.900]` / `[0.723,0.827]`）和 `0.879/0.762`（SD 0.35；`[0.832,0.915]` / `[0.705,0.812]`），远低于名义 97.5%；把敏感度扩到 L=20/30 后仅升到 `0.875/0.812` 与 `0.900/0.792`，95% MC intervals 仍未接近名义覆盖。低相关 cell 也出现轻微 undercoverage；在 SD 0.10 下 half-width≤0.02 仅 `rho=0` 的 34/240 和 `rho=0.3` 的 2/240 达到，其余 cell 为 0/240。所有 loop means 正且分母为 planned/valid/failed/abstained=`2400/2400/0/0`。结论仅限所声明模型：block-length hull 和增加 draw 数不能替代实际依赖界；延长 block 有有限改善但没有解决高相关失覆盖。因此不改 `lane_contract_v2.json` 中已提的主 L=2/5/10 规则，也不据此估计真实 HMC rho。

**替代区间方法对照（2026-11-25；同一合成样本种子）：**[`c_lane_interval_alternative_coverage_20261125_v1`](../../results/wilson_loop/c_lane_interval_alternative_coverage_20261125_v1/README.md)在 2,400 个同分布样本上比较已知-rho 协方差 delta benchmark、Newey–West HAC bandwidth 5/10/20/30 和 stationary bootstrap mean-block 5/10/20；图示 coverage Wilson MC intervals 与 half-width。高相关 `rho=0.8/0.9` 时，已知参数 benchmark 覆盖率约 `0.975–0.988`；但它知道真实 rho/log-scale 且对非线性 Creutz 只用 delta 近似，不能部署，且低噪声 iid cell 覆盖率 `0.954`（95% MC `[0.920,0.974]`）也低于 nominal。HAC 在 `rho=0.9` 的最佳 bandwidth 覆盖率仅 `0.812`（SD 0.10）/`0.796`（SD 0.35），stationary bootstrap 的最好结果分别 `0.767/0.767`，对应 MC 区间均远低于 0.975；各自区间虽然比 covariance benchmark 窄，却不能支撑 nominal coverage。每个 method 的 planned/valid/failed/abstained dataset 分母为 `2400/2400/0/0`。因此当前被测的非参数区间都未跨越长相关假设场景的 calibration gate；不挑最有利 bandwidth/block，也不更改 C lane confirmation protocol。

**下一步：**(0) **已完成（PR #6）**：Wilson C/F task adapter 将 C 的四 loop means / chain support / gap-TV metadata 与 F 的 propagated force-unit q/h/x/spectral/thermal envelopes 分开映射到 `core/evidence.py`；缺项进入 `RunState.abstained`，完整 metadata/denominators 最多到 `draft`，不同 chain ID 不被解释为独立。(1) canonical stout ID 的开发包映射与 `selected_protocol -> common/lanes` 结构映射已经完成；独立 reviewer 仍须检查 `chi` 符号、loop 索引、force stencil、单位、边界、action/static-source 与两 lane alpha 分配，并审阅 4 项 force-level systematic bound 的传播和是否遗漏/重复计数，不得将两个 estimand 合并。(2) 覆盖校准的 AR(1)、有限依赖、颜色类 empirical-Bernstein 与 Markov 支持界报告已完成：不能只增加 draws、调 bandwidth/block，或假设一个未收据化的 gap；在没有独立、可证明的生产依赖 envelope / saved-chain `gamma_ps` 下界和 loop 支持域时 C lane 继续 `ABSTAIN`。不要重跑已完成 synthetic DGP；只有新证据能改变 release 可行性时，才做不同的纯 CPU 方法诊断。(3) 对 C lane 取得独立、获授权 calibration package 后再估计 precision/coverage，随后才冻结 confirmation。(4) 对 F lane，补独立 3×3 谱/overlap 与 matched-`N_t=32` 输入，逐项形成 q/h/x 和 model-truncation 上界、转换到力单位并给 simultaneous intervals；没有正 reference-force 下界即 abstain。(5) 任何新数据/设备运行前都需相应 owner 授权；不访问 gap、validation、shared holdout、confirmation 或 GPU/QUDA。所有新增诊断须带图或可复查文字，列 planned/valid/failed/abstained 分母与失败原因。维持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，本 TODO 保留。

### 2026-11-25 C-lane 颜色类 empirical-Bernstein 续查

[新诊断](../../results/wilson_loop/c_lane_colored_empirical_bernstein_20261125_v1/README.md)在已声明 Gaussian-copula Beta moving-sum 合成 DGP 上加入 Maurer–Pontil Theorem 11 颜色类 empirical-Bernstein，并扫描 `n={100,500,2000,5000}`、`m={0,5,10}`，每个参数 cell 250 个 paired-seed datasets。定理适用于相互独立但可不同分布的有界变量；本模拟中 `index mod (m+1)` 的每个 loop-coordinate 色类由不重叠创新构成独立样本。它仍条件依赖事前正确的色图与 support；真实 HMC 的 `m` 未知，不能把这个色图移植到生产。

每种方法 planned `12000` 个 dataset。颜色类 empirical-Bernstein 有 `1426` 个有限区间、`10574` 个触零无界区间；有限区间在该合成网格中 `1426/1426` 覆盖真值，逐 cell Wilson Monte Carlo 区间见 CSV（最小样本 cell 的区间很宽）。Graph-color Hoeffding 为 `0` 个有限、`12000` 个无界。**两者都没有 precision pass：valid/failed/abstained=`0/0/12000`，half-width `≤0.02` 通过数 `0/12000`。**有限的 empirical-Bernstein 区间只出现在 `m=0,n≥2000` 的 cell；其 cell median half-width 约 `1.025–5.144`，远高于 `0.02`。图显示有限区间覆盖、release fraction 和半宽随样本数变化。

结论：方差自适应能在这个合成 DGP 的部分弱依赖、大样本 cell 避免 Hoeffding 触零，但并未形成可用 C-lane 校准，也不改变主协议。下次不要仅扩充相同 DGP 的样本数；只有拿到独立审阅、事前可证明的生产依赖 envelope 和支持域后，才可评估这些 conditional bounds。无此输入时继续 `ABSTAIN`。理论依据：[Maurer & Pontil (2009), Theorem 11](https://arxiv.org/abs/0907.3740)。

### 2026-11-22 历史交接：两条 lane 已选，数值默认见上方 2026-11-25 提案

本段有限-$N_t$推导与候选物理界仍是有效理论背景；其中“暂不选 R/T/kernel”已由上方的 method-default proposal 更新。不得把 D0–99 development 诊断升级为确认性选择、基态认证或物理 score，也不得重跑已经归档的窗口 bootstrap、force 图、power-cost 或同一 toy。不得启动 GPU 或打开 D100–119、D120–139、D140–199；`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 和本 TODO 保留。

**2026-11-22 有限 `N_t=16` 理论审阅已完成：**见[谱分解、误差表与文字数据流](../../results/wilson_loop/finite_nt_thermal_bound_review_20261122/README.md)。transfer-matrix 展开将静态源激发项 `Q exp(−Δ_Q t)`、热迹无源激发项 `H exp(−Δ_0(N_t−t))` 和混合项分开；有限 `N_t` 下增大 `t` 会降低第一项的指数、同时缩短第二项的抑制区间。`N_t=16`、候选 `t=4…8` 的补时长是12…8，但缺少独立的谱间隙与 kernel-dependent overlaps，不能给出污染数值。Creutz lane可作为固定`k,R,t`的有限时观测量；ground-state force lane仍须将对数污染传播到`Δ_RΔ_t`层并满足事前误差预算。没有拟合、模拟或打开封存split。引用的有限温度迹表示与零温 Wilson-loop 谱表示分别来自原始论文[Appendix A](https://arxiv.org/abs/2110.11659)和[static-force spectral decomposition](https://doi.org/10.1103/PhysRevD.105.054514)。
**零温界的有限 `N_t` 接合审计也已完成：**已有 `|χ−f₀|≤log(1+Qe^{-Δt})` 仅在正的零温前向谱下成立；加入热迹与混合项后不能沿用单点 `Q/gap` bound。报告 §5 现在给出带独立 `Q/H/X/Δ` envelope 时的四角和 force-level 保守界。当前这些输入均未测得，所以它是未来认证合同，不构成当前 pass。

**当前可执行边界（由上方 2026-11-25 提案细化）：**不再从 D0–99 选择确认性 `R/T/kernel`，也不重跑现有 `Q/gap` toy/窗口 bootstrap。`R/T/kernel`、lane alpha、数值门和 F 的误差预算已有可审阅默认值；剩余缺口是独立 review、独立 calibration/confirmation receipts、谱与热污染界、common metadata 以及数据/设备授权。不得启动 GPU 或打开 D100–119、D120–139、D140–199。界限未闭合时继续 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 当前用户决定：有限-T Creutz 与基态离散静态力同时保留为两个 estimand lane

**目标选择已完成；确认性物理输入与独立证据仍未冻结，TODO保留，`physical_score=null`。** 用户选择有限-T `χ_k(R,T)` 与 ground-state `f₀(R+1/2)=U₀(R+1)−U₀(R)`；2026-11-25 的默认 primary、kernel、精度/多重性和 F 污染预算见本文件开头与 [`lane_contract_v2.json`](lane_contract_v2.json)。[双 lane 定义、认证条件和文字数据流](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/estimand_decision_review.md#0-当前选择两条-estimand-lane-分开交付)仍保留为估计量背景；绝对势外锚不是当前 lane 的前置项。

**最新边界确认（2026-11-26）：**方法默认已提出，但不能把它写成物理认证或测量授权。C lane 的 D0–99 precision pass 仅为 retrospective numeric preflight；synthetic coverage 报告显示在长相关假设下已测的 block bootstrap、stationary bootstrap 与 HAC 均不能保证 nominal coverage，known-rho delta benchmark 又依赖生产不可得的真参数且有弱 undercoverage。**此前“kernel ID 映射和正式 `common/lanes` metadata 也未核实”已过时：**开发包 canonical kernel ID 与 preflight 名称的结构化身份 crosswalk、`selected_protocol -> common/lanes` 映射及 v9 检查报告均已完成；这不提供 production-link/source/action receipt、独立审阅或物理认证。F lane 的谱/热/mixed-sector receipts 仍全空。框架可复用方向见 [`framework_extensibility.md`](../../doc/framework_extensibility.md)：C lane 需绑定 loop support、归一化和共同 block-chain receipt，F lane 需绑定谱界并传播到 lattice-force 单位；建议的 shared typed evidence envelope 目前不是已实现 runtime。当前只在收到新、可审阅的数据-free方法问题时继续做依赖界/abstention 方法；生产 evidence 仍需独立 data receipt 与 owner authorization。不得启动 GPU，不打开 gap、validation 或 shared holdout。`GROUND_STATE_FORCE_UNCERTIFIED` 与 `physical_score=null` 保持，本 TODO 保留。

- **Lane C（有限-T Creutz）**：primary method default 为 stout kernel 下 `R=2,T=5` 的绝对 χ；window-slope force、T依赖及成本为 secondary 诊断。不同 smear 一般改变 overlap 与有限-T 值，故 paired `χ_k−χ_identity` 是观测量差，不能直接写成对共同真值的误差改善。数值 gate 即使通过，也须独立校准/确认后才可认证精度或预定义差值。
- **Lane F（基态离散静态力）**：primary method default 为固定格距/体积/静态源约定下 `R_mid=2.5` 的 `f₀` 差。窗口估计、χ长T趋势、同draw漂移只是 secondary 支持证据。目前 `GROUND_STATE_FORCE_UNCERTIFIED`。需要独立激发态/热污染界及谱/多-T证据；不能把 χ 的高精度、窗口漂移小或误差条窄当作基态认证。continuum/格距外推不在当前 primary estimand 内。

**历史接手指令（2026-11-21；lane contract 已在 §9 补齐）：**不再要求重交两套 analysis contract。当前唯一新增理论项见文首：补有限 `N_t` 热绕行边界的公式结构和所需独立输入。两lane仍可共用D0–99 draw作为development描述，但不能互相替代或称独立验证；不得从已看R/T挑确认性primary，亦不得访问D100–119/D120–139/D140–199。

### 2026-11-21 新增：同 draw 的窗口漂移与候选 difference-of-differences（CPU）

此前逐窗误差条不足以说明窗口差的精度；本轮补齐[同draw窗口contrast图文](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/force_window_contrast_20261121_v1/README.md)、[图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/force_window_contrast_20261121_v1/late_minus_early.png)、[全部117行CSV](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/force_window_contrast_20261121_v1/contrasts.csv)与逐draw数组。只重放现有D0–99的5000个原block draw：冻结transaction三hash、protocol hash、原window-force逐项结果及保存的indices均完全匹配后才计算 `D=f_late−f_early` 和 `D_candidate−D_identity`。20个length-5 blocks，5000 planned/5000 valid/0 failed；5000不是独立gauge样本数。没有新生产或新模拟dataset。

identity late−early在Rmid=1.5/2.5/3.5分别为 `0.002348 / −0.028420 / 0.044858`，点态95% paired bootstrap区间为 `[−0.003148,0.007715] / [−0.051845,−0.001723] / [−0.048075,0.159858]`。Rmid=2.5给出实际窗口漂移警示；该区间未经多重性校准，不能升级为确认性拒绝。六个候选在此R的late−early漂移相对identity改变 `+0.00993…+0.01371`，六个paired区间均跨零；当前数据不能分辨“smearing减小窗口漂移”。Rmid=1.5六个候选各自漂移的点态区间不跨零，同样仅是开发期观察，不据此挑核或宣称物理偏差。

[脚本](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/force_window_contrast.py)拒绝覆盖已有输出；5项解析/输入self-check通过，既有force focused tests **4 passed**，图已视检。所有窗口对（nominal−early、late−nominal、late−early）、所有kernel/R和difference-of-differences均保留，不能只引用有利项。用户已选择有限-$T$ Creutz 与基态离散静态力两条独立 lane；目标选择不再是待办。**历史后续指令已由 2026-11-22 双 lane 审阅稿取代：**候选统计 contract、有限-$T$污染界、格距/体积误差项与文字数据流已经整理，不要重做。当前仍待审阅的是数值容差和确认性选择；未获审阅前，D0–99 contrast 只作开发诊断，`physical_score=null`，本 TODO 保留。

### 2026-11-21（Asia/Shanghai；2026-11-20 UTC）D 链 development 100/100 完成，A/B/C 与 APE/stout 图文诊断已运行

独立输出目录中的单配置 smoke job 128539204 已完成，D cfg 0 / HMC trajectory 401 的 NERSC checksum、raw SHA 和 loops/measurement receipt 均通过。图文诊断见 [smoke 报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/s16t16d_smoke_20261120/README.md)及[候选成本图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/s16t16d_smoke_20261120/smoke_cost.png)：总计 463.45 s，其中 kernel 447.45 s；两种 10-step stout 候选分别耗时 173.34 s 与 176.38 s，APE 候选为 1.08–5.35 s。它只有一个配置，只能估算执行成本，不能比较物理效果。

历史稳定快照（2026-11-20 16:56 UTC，已被下列终态100/100复核取代）：98条连续记录 IDs 0–97、NPZ shape (98,7,4,5)，冻结 generation 与逐行 loops hash通过；冻结D manifest SHA=1ab67540cafe1ee12cafb3df653c47f30480e75b41b6b633dd7334c69cdd7f4d，raw gauge SHA / hmc_trajectory逐项匹配且trajectory 98/98唯一。未重读raw gauge。该时刻 scheduler仍RUNNING、elapsed 12:03:05，stdout到cfg97。

**终态与完整性（2026-11-20 17:08–17:14 UTC）**：既有 Slurm job **128540026** 以 `COMPLETED`、ExitCode `0:0` 结束，elapsed `12:15:58`（start 12:52:35 UTC，end 2026-11-21 01:08:33 集群本地时区）；日志最终到 cfg99。稳定三件套由 `check_resume(..., verify_gauge=False)` 返回100；IDs 0–99连续，NPZ shape `(100,7,4,5)`、loops全有限、generation=`dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e`。最终 NPZ SHA=`da8cc5d72481475a8cd6d821692db2e21555c0bd5b1849747dc75a946dbd7209`，provenance SHA=`082ad7060e776f6e724ee02ac1de9c94e706332eb875019f3b9d1c45d4e9e82b`，marker SHA=`0ff2766e4550d0a687d051f44376af5528cb047b05c556912b50ad5c9833951a`；冻结manifest SHA仍为`1ab67540cafe1ee12cafb3df653c47f30480e75b41b6b633dd7334c69cdd7f4d`。逐配置 gauge SHA 与 `hmc_trajectory` 对照通过100/100，trajectory唯一100/100；没有重新读取raw gauge。仅将这三件套和 stdout/stderr 复制到[本地development副本](https://github.com/DianjunZhao/LatticeArena/tree/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/s16t16d_development_20261120)，没有复制raw gauge、gap、validation或holdout。

文件级 reference gate runner 已在完整事务上输出[development-only诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/reference_gate_d_development_20261121/REFERENCE_REPORT.md)、[窗口/配对差图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/reference_gate_d_development_20261121/reference_windows.png)、[signed-z图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/reference_gate_d_development_20261121/reference_window_z.png)和[joint-max敏感性图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/reference_gate_d_development_20261121/reference_joint_max.png)。在未冻结的阈值2.5下，A/B point-max提案统计量均为2.0965，显示 `PROPOSAL_DIAGNOSTIC_PASS`；C centered q95=2.7408、uncentered q95=4.0844，均显示 `REJECT_WINDOW_INSTABILITY`。三种提案给出不同结论，且未做family-wise calibration、无法发现所有窗口共有的偏移；runner状态仍为`PROPOSAL_NOT_FROZEN`，`production_score=null`，不能称reference物理认证。

新增[APE/stout配对风险与成本诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_paired_diagnostic_20261121/PAIRED_REPORT.md)与[风险—成本图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_paired_diagnostic_20261121/paired_risk_vs_cost.png)只使用相同D0–99开发样本、20个length-5 blocks和500×500共享draw。三个nominal T窗口下六个候选的 `risk(identity)/risk(candidate)` 点值约4.84–12.11，95% paired block-bootstrap区间下界约2.16–4.99；500次外层中498次有效、2次因identity bootstrap loop非正而保留为无效。该风险下降只是当前未认证reference上的开发样本统计量，不能证明物理势更准确或候选优于物理基线。实测每配置 `kernel+loop` 均值约：APE 5步0.75s、Stout 5步87.49s、APE 10步1.26s、Stout 10步174.79s；单GPU、同一顺序测量，不是 matched-walltime 比较。Stout约慢两个数量级而风险区间与相应APE接近；应将其作为实现效率/成本结论，不解释成物理不等价。

因此本任务仍未完成：窗口统计的解析复核已确认，同一数据上的 A/B/C 和其 family-wise 校准都无法排除跨所有窗口的共同势偏移；这是不可识别性，不是增加 bootstrap draws 或调阈值可解决的问题。推导与文本诊断见 [`reference_gate_design.md` §9](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/reference_gate_design.md)。候选离散静态力的 synthetic 负控现已完成：[`offset_free_force_diagnostic.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/offset_free_force_diagnostic.py)、[图文报告与原始输出](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/offset_free_force_synthetic_20261121_v1/README.md)显示对共同偏移的最大力差为 `6.66e-16`，人为的 R 依赖偏移产生预期相邻力差 `0.020/0.030/0.050`；聚焦测试 3 passed。该诊断只验证代数和代码，不检测真实数据的共同误差、不校验基态。用户现已选择有限-T Creutz 与基态离散静态力两条 lane；两 lane 的 estimand、比较路径、失败/弃权规则、有限-$T$污染公式和格距/体积边界已在[`estimand_decision_review.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/estimand_decision_review.md)审阅稿中，不应再作为 CPU 待办重复起草。未完成的是确认性数值选择及独立污染证据；当前保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED` 与 `physical_score=null`。D120–139 当前未获授权；D100–119保持 gap，D140–199 shared holdout继续封存。

### 2026-11-21 新增：D0–99 offset-insensitive force 数据探索（CPU，未改变 estimand）

用已完整核验、已公开的 D0–99 loops 完成了 T-window slope force 与 Creutz ratio 两种估计量的配对探索；没有读取 D100–119、D120–139 或 D140–199。脚本为 [`development_force_diagnostic.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/development_force_diagnostic.py)，图文、CSV、原始 bootstrap 索引及输入 hashes 见[诊断报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_force_diagnostic_20261121_v1/README.md)；聚焦 CPU tests **4 passed**。按长度5形成20个连续配置块，所有 kernel、R、T 与估计量共用5000个 block-bootstrap draws，5000/5000完整正值。identity 的 T-window force 在 $R+1/2=1.5$ 处约为0.186–0.189；在2.5处从早窗0.1173变到晚窗0.0888；在3.5处为0.0968/0.1097/0.1417，晚窗点态95%区间为[0.0458,0.2613]。identity Creutz force 在 $R+1/2=3.5,T=7\to8$ 为0.1815，点态区间[-0.0634,0.4948]。这些结果显示大R的 finite-T/window 敏感性和较宽不确定度，不支持当前样本建立稳定 plateau；APE/stout 配对差图只描述本 development 样本，不判定谁更接近真值。区间为未做 family-wise 校正的点态 bootstrap 区间，20个 blocks 而非5000个独立样本；分析没有产生 external anchor、ground-state 认证或 `physical_score`，也不授权 validation/holdout。

历史状态（约16:37 UTC，95/100；已由16:47 UTC核验更新）：约16:37 UTC对远端稳定提交三件套做只读核验：95条连续记录 IDs 0–94，NPZ shape (95,7,4,5)，generation=dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e；NPZ SHA=d851226ed0681655a64ad8dcbadafc41a389b8f036b64827e6452acc3fecf406、provenance SHA=33c30c6879668619f61758854109ce07112c1fa6379fd86765a3f71908f26be5、marker SHA=2aabe784a34c5002312d1771266fb5526f564e5ee5f8ee58e72eee28b9dcb446。远端 check_resume(..., verify_gauge=False) 返回95；marker读前/读后文件hash稳定，IDs 0–94连续、loops有限、逐行loops hash及冻结generation通过；冻结D manifest SHA=1ab67540cafe1ee12cafb3df653c47f30480e75b41b6b633dd7334c69cdd7f4d，95条记录的raw gauge SHA与hmc_trajectory逐项匹配且trajectory 95/95唯一。未重读raw gauge；raw SHA和NERSC checksum来自测量时provenance。约16:34 UTC的squeue/sacct仍为RUNNING、elapsed 11:40:52，stdout最新为cfg94（441.06 s），End仍Unknown。文本进度：0–94已提交 | 95% | 5项待提交；未复制数据或运行统计分析。

历史快照（16:22 UTC bundle、16:23 UTC scheduler；当前终态与图文诊断见文首最新审计）：完整 D development IDs 0–99 作业 128540026 按冻结 RunSpec 运行（单 DCU，sbatch 请求 24 h）。16:22 UTC 只读核验远端稳定提交三件套：93 条连续记录 IDs 0–92，NPZ shape (93,7,4,5)，generation=dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e；NPZ SHA=5bb5dbb0d3c96da98b8dfeb3f5c6e29f1b55d03d568017c796668209bc44d012、provenance SHA=8685438057d322f9f61758854109ce07112c1fa6379fd202cd51f90b56721261、marker SHA=a046d77f8eaef995d832e85edb14c0e5e9e921761af89b19075c8cf01752abe6、loops SHA=edf360c0dde75b63b436ec686591a8126f8c194ebd16124d7c76bc3d0879e2ce。远端 check_resume(..., verify_gauge=False) 返回93；marker读取前后稳定，IDs 0–92连续，loops全有限，逐行loops hash及冻结 generation 通过；读取冻结 D manifest 后，93条记录的 raw gauge SHA 与 hmc_trajectory 均逐项匹配，trajectory 93/93 唯一；manifest SHA=1ab67540cafe1ee12cafb3df653c47f30480e75b41b6b633dd7334c69cdd7f4d。没有重读raw gauge；raw SHA与NERSC checksum来自测量时的provenance。16:23 UTC 的 squeue/sacct 仍为 RUNNING、elapsed 11:31:08，stdout最新为cfg92（439.73 s），End仍Unknown。文本进度：0–92已提交 | 93% | 7项待提交；本轮只做状态和稳定事务/manifest 身份核验，没有复制数据或运行统计分析。

需保留的审计异常：较早两次61行快照的aggregate loops hash分别为ddcde900…与f0b7e961…。在较晚快照中，61/62行前缀 hash 与f0b7e961…及e42dfd1a…一致；差异仍集中在更早的ddcde900…快照。由于该快照没有逐行hash矩阵，无法区分早期结果被其他写入者替换与该次审计/快照错误。本地results/wilson_loop可见NPZ仅有旧版不同shape的development/validation数组和单配置smoke，没有当前D作业对应的61/62行备用bundle。16:22 UTC的93行历史bundle曾可由marker、逐行hash和check_resume独立验证；最终100行bundle也通过同类验证，但早期差异根因仍未知。作业结束后在最终报告中保留这一限制；若找到旧逐行收据或外部备份，再定位差异。完整100行终态核验前不运行reference/window、APE/stout score或统计分析。

**历史 RunSpec 分区（当前访问边界优先）：**D IDs 100–119保持 gap，D IDs 140–199继续封存；旧 RunSpec 曾把120–139列作内部验证候选，但该区间当前未获访问授权。Slurm脚本为 [wilson_d_development_20261120.sbatch](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/wilson_d_development_20261120.sbatch)。
### 2026-11-21 完整性复核：保留 TODO

Wilson-loop 生产测量、真实 APE/stout 配对和 physical score 尚未完成，本文件不能删除。若将“F4 的 ΔH / 接受率未做”理解为当前所有生产链，结论已过时：新 D/E 链的逐轨迹 ΔH、accept/reject、raw payload identity、自相关及图文诊断均已完成。仍缺的是旧 `protocol_v4` 所指 B 链的历史 receipt；它不阻塞当前 D 链测量，也不能用新链替代。P4 CPU synthetic gate / power-cost / nested-prefix 诊断已经完成；剩余 P4 工作是有 GPU 输入的 Wilson-loop 与 APE/stout 物理比较。

**历史完整 CPU/GPU-free suite（2026-11-21）**在当时工作树为 **385 passed, 1 skipped, 1 warning**；2026-11-22 随 Optimize matrix-free Chebyshev/sandwich CPU 增量重跑后为 **418 passed, 1 skipped, 1 warning**（命令和解释见 Optimize / Pion TODO）。唯一 skip 是缺少 CuPy 的 stout parity test；warning 是 Wilson projection rejection 测试的既有 `RuntimeWarning`。该 suite 不验证远端 QUDA、生产 APE/stout physics、reference 或 physical score。

**本次裁决与下一工作边界：**“F4 生产 ΔH/接受率未做”若指当前新链，则不正确；D/E 的 HMC receipt 和质量诊断已有图文。若特指旧 `protocol_v4`/B，则历史逐轨迹 receipt 仍缺，不能由 D/E 代替。P4 扩展控制也已有独立报告，不再重复同一 synthetic generator。用户已完成有限-T Creutz 与基态静态力的目标选择；[双 lane 决策记录](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/estimand_decision_review.md#0-当前选择两条-estimand-lane-分开交付)已包含候选估计量、比较族、有限-$T$/格距误差、失败/弃权规则及文字数据流，**下一位 agent 不再重交这份协议**。确认性数值仍未冻结；已读 D0–99 图只作开发证据，未获审阅和授权前不启动新 GPU、不打开 D120–139或shared holdout。

**后续指令（已由 2026-11-22 双 lane handoff 更新）：**两条 lane 的分析合同、统计路径、失败/弃权映射和有限-$N_t$ 热污染公式已形成可审阅文稿；不要重复起草，也不要从已查看的 D0–99 选择确认性 kernel/R/T。有限-T Creutz 的确认性 kernel/R/T、精度与多重性，以及基态力的谱/热污染容差和格距/体积误差仍需研究者审阅后才能冻结。当前维持 `NOT_READY/UNCERTIFIED` 与数据封存，不做拟合、bootstrap、GPU 或 split 读取。已有 force、window contrast 与 APE/stout 风险—成本结果都来自已观察的 D0–99 development 数据；未来若获准新增诊断，必须列 planned/valid/failed/abstained 分母、失败原因、图或可复查文字及适用边界。

**CPU 方法方案审阅稿已具备；不要重复起草。** [`reference_gate_design.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/reference_gate_design.md) 已列共同数据流、A/B/C 窗口 gate 的定义差异和失败状态，给出共同偏移不可识别性的推导、离散静态力 / Creutz 的公式与有限-$T$/格距边界；双 lane 目标的具体分析合同现见 [`estimand_decision_review.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/estimand_decision_review.md)。早期草案中的绝对势外锚是历史候选，不是当前两条 lane 的前置项。现有纯 CPU 测试和共同偏移负控均已完成；proposal 仍未冻结，没有 production score 或数据读取授权。参考文献只提供方法先例，不替本任务提供谱/热污染数值或认证当前数据。当前物理误差容差和确认性统计规则仍待研究者审阅，但不得因此重复同一 toy 或扩大 D0–99 诊断。

**历史接手指令（已完成）：**双 lane 的 estimand、候选统计路径、失败/弃权映射、文字数据流和有限 `N_t` 热绕行项审阅均已版本化；详见文首两份报告。不要重复起草或复算示意敏感度图。独立 gap/overlap、热态/混合项界仍无数据支持，所以 `GROUND_STATE_FORCE_UNCERTIFIED` 保持有效。

**历史执行指令（已完成，保留作审计记录）：**输入 manifest/raw hash preflight、单配置 GPU smoke、D IDs 0–99 development 测量、identity/receipt/失败审计、reference/window 图文及 APE/stout development 配对诊断均已完成；终态和限制见文首。不得再监控或提交旧作业，不得把旧的“reference gate 通过后测 D IDs 120–139”理解为当前授权。D IDs 100–119 保持 gap，120–139 未获授权，140–199 保持封存。未来若获准做独立确认，仍须报告逐配置 paired-risk 区间、reference/污染诊断、block-length 与 walltime 成本、失败/弃权表和解释文字；样本不足时标 `INCONCLUSIVE`。

### 2026-11-20 复核：新 D/E 链 F4 质量诊断已完成，物理 loop 对照仍未运行

本机没有 GPU/MPI 栈或本地 raw gauge 副本；远端 Kunshan 可运行 PyQUDA/DCU。本轮两条全新链已完成，并只把 receipt、逐轨迹日志、manifest 与诊断图文复制到本地，没有复制 raw gauge files。旧 live audit 已读取 S16T16/S16T16B/S16T16C 共500个 NERSC 文件，raw-file SHA 500/500匹配各自 manifest；三目录重叠 payload 相同，B/C还是同 seed replay，不能当独立 ensemble。图文与逐配置CSV见 [live archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/README.md)。不要再索取这批 gauge bytes 或重做 ID/hash crosswalk；当前未完成的是 Wilson-loop 生产测量与 matched-cost stout/APE 配对，不是 HMC 全轨迹 receipt。

### 2026-11-20 新 HMC 生产 receipt 与诊断已完成

receipt-preserving runner [`hmc_production.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/hmc_production.py) 与[诊断器](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/hmc_production_diagnostic.py)通过本地 synthetic receipt 图文验证与 Kunshan CLI / Slurm `--test-only`。主链 protocol [`hmc_chain_20261120.json`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/hmc_chain_20261120.json) 为16⁴、β=6、seed20261120、热化400、BAB(120 steps, τ=0.5)；job **128526595** 完成1396条轨迹，其中996条生产、982次接受，保存200个配置，raw payload hash 200/200通过。接受率 0.98594，exact binomial CP95 [0.9765,0.9923]；ΔH 均值0.00117、SD0.06184；plaquette均值0.5936106、初正配对τint约3.76。receipt、逐轨迹表、自相关/block表与四张图见[主链诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_production_20261120/diagnostic/README.md)。

独立 anchor chain protocol [`hmc_anchor_20261121.json`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/hmc_anchor_20261121.json) 使用seed20261121、另起随机SU(3) links、热化400；job **128528670** 完成896条轨迹，其中496条生产、483次接受，保存100个配置，payload hash 100/100通过。接受率0.97379，exact CP95 [0.9556,0.9860]；ΔH均值0.00320、SD0.05585；plaquette均值0.5937074、τint约4.03。见[独立链诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_anchor_20261121/diagnostic/README.md)。[跨链图文对照](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_chain_comparison_20261120/README.md)显示 plaquette 均值差9.68×10⁻⁵；按 trajectory block length 1/2/5/10/20/50，其对 combined block SE 的比为3.29/2.59/1.97/1.60/1.30/1.01。block sensitivity 提示误差受自相关处理影响；两条单链的 acceptance/plaquette诊断不证明平衡、topological tunneling或物理正确性。`physical_status`仍为`NOT_RUN`。

本轮本机只读复核再次确认 D receipt/trajectory/manifest 的 200/200 和 E 的 100/100 行身份、trajectory 与记录 hash 一致；但本地副本中原始 NERSC 文件为 0/200 和 0/100，严格 `verify_inputs` 因缺失配置 0 的原始文件而不能在本机重算 payload SHA。逐字节 200/200、100/100 结论仍由 [Kunshan live archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/README.md) 的远端 raw-file 检查支持；本机复核只覆盖 receipt / log / manifest 内部一致性。

审计基线：此前全套 CPU / GPU-free 测试为 **170 passed, 1 skipped, 1 warning**；新增 Optimize 异常收据和 Pion bound-count 审计后的历史快照为 **222 passed, 1 skipped, 1 warning**。加入 D-only gap-profile / multi-start 后为 **243 passed, 1 skipped, 1 warning**；加入 Optimize contract tests 后为 **254 passed, 1 skipped, 1 warning**；加入 Pion 稳定两态执行器和 bootstrap receipt 后曾为 **265 passed, 1 skipped, 1 warning**；加入 Wilson 文件级 reference runner 后，最新全仓复跑为 **274 passed, 1 skipped, 1 warning**（2026-11-20，`PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -q -p no:cacheprovider -rs`）。唯一跳过项是本机缺少 CuPy 的 stout parity test；warning 是已知 Wilson projection rejection `RuntimeWarning`。F4 新 D/E 链逐轨迹 ΔH/接受率及 P4 CPU synthetic controls 已完成；本文件仍保留，因为 Wilson-loop D production measurement、真实 APE/stout paired physics result 与正式 physical score 尚未完成。

### 2026-11-20 CPU 续查（提交 D 链 GPU 作业前的状态截面）

新增 [D 链 RunSpec](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/protocol_d_20261120.json)，绑定 HMC 输入 manifest SHA-256 `1ab67540…7f4d` 与测量/APE/stout/统计/身份源码 hashes。Wilson split 固定为 D IDs 0–99 development、100–119 gap、120–139 internal validation；D IDs 140–199 继续封存为 Pion/Optimize/Wilson 共用 blind holdout，规格没有授权读取或测量该区间。manifest 中 ID 是零基保存配置序号，每行 trajectory 用于和 HMC 轨迹交叉核验。

`measure.py` 新增 `measurement_input_manifest`：在导入 CuPy 前检查允许的 split、冻结源码 hash、manifest bytes hash/schema、ensemble、geometry、目标 IDs 与文件存在性；NERSC parser 在同一次读取中计算完整 raw-file SHA，并在把数组传到 GPU 前对照 HMC manifest 的逐配置 SHA。provenance 写入 manifest hash 与对应 trajectory。新测量记录 host read、device transfer、每候选 kernel/loop 时间；CuPy 计时点同步当前 stream，避免异步执行使 walltime 偏小。`total_seconds`涵盖读取/传输/测量，但不含压缩结果写盘、receipt和画图时间；运行报告需另列完整 job walltime。旧 protocol 未声明 manifest 时保持原行为。`stout.py` 现在跟随输入 backend，在 NumPy/CuPy 上使用相同的空间局域公式；CPU 分析所用 leading-order 弱场配对为 `rho=alpha/4`，协议明确它不等价于非微扰平滑半径。新候选及各参数配对都列在 RunSpec 中。

针对性验证：`test_wilson_loop.py`、stout 两组接口测试及新增 manifest preflight 测试共 **56 passed, 1 skipped**。测试覆盖 manifest/hash/split/holdout 拒绝路径、逐配置 raw SHA 对照、kernel/loop 分项计时、stout covariance/locality/identity 与默认 APE 不变；GPU backend 因本机没有 CuPy/CUDA 未实测。规格中的 D 120–139 仅20个验证配置（名义4个长度5 block），若区间宽则必须报告 `INCONCLUSIVE`，不能打开共享 holdout。此状态截面对应 full D job 提交前；后续 GPU smoke 与 job 128540026 进度见文首。

## 1. 当前已完成的有限范围

| 项目 | 结论与证据 |
| --- | --- |
| P0 pending 恢复 | 同一 spec 中断 2/3 后续到 3；IDs、loop 数组、逐行 hash 与 clean run 相同；ledger 区分增量成本。见 [恢复诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_resume/README.md)。 |
| P0b 投影域（有限范围完成） | 新的 126 格 determinant-phase 受控扫描中，支持域 63/63 通过，域外策略拒绝 63/63；输入相位控制误差最大 $8.2\times10^{-12}$，切口外双侧协变残差最大 $9.9\times10^{-11}$。精确切口端点 7 格出现中心分支协变跳变，已单列，未伪称全局连续。见 [受控相位图文诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_projection_domain_v2/README.md)。 |
| stout 可选 kernel | `build_kernel(..., kind=stout)` 显式 opt-in；默认 APE 分支逐值未变。`operator_contract_for('stout')` 声明 per-staple $\rho$ 与源码身份。原有小场 response、covariance/locality/坏参数/identity CPU 诊断见[三方案小场 loop response](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_stout_interface/README.md)；NumPy/CuPy backend 已实现。桌面缺 CuPy 的 parity test 仍是 `SKIP`，Kunshan 单配置 GPU smoke 已通过；D0–99 全样本作业是否结束以文首最近可验证快照为准；尚无完整样本上的 APE/stout 物理比较。 |
| P1a 事务 | marker 原子替换；10 类缺文件/篡改故障均拒绝混拼。见 [事务矩阵](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_transaction/README.md)。 |
| P1b NERSC checksum | 支持声明格式的 header 32-bit word sum；冷场 checksum `ff400000`；错误 header checksum 即使附正确私有 MD5 仍拒绝。见 [checksum 诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_nersc/README.md)。 |
| P2 invalid evaluate | 无效候选 score 为 null 并留 reason；坏 identity fail-closed；Vref 和 paired nominal 有检查。见 [invalid 诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_invalid/README.md)。 |
| P2b 统计口径 | coverage=0.983 是 toy 下的近似目标覆盖诊断，不是保守性证明；block / $\tau_{int}$ 依据与多重比较仍待更大生产实验。 |
| P3 有限 $N_t$ | [谱说明](https://github.com/DianjunZhao/LatticeArena/blob/6def5be2585fe5bed11d050ac7490147bc58e1d1/doc/finite_nt_scope.md)已澄清：有限周期热迹的正反传播项不是所有 Wilson 圈都可直接简化为等幅 cosh；窗口 paired z 按同 draw 差值计算，仍未进入 gate。 |
| F0–F3 框架 | receipts 绑定本次 code/input/run；缺 hash 不 PASS；比较器拒绝非正风险；proposal 有外部预算；RunState physical 与 conditional score 分离。当前 comparison 仍为 draft/failed，`physical_score=None`。 |
| Toy analytic force CPU audit | [新诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261120_hmc_force_fd_v3/README.md)比较两个 $2^4$ SU(3) 场中全部512个 link-generator 分量与中心差分，五个步长共5120行；场依赖 action 的显式坐标核对残差 $2.56\times10^{-13}$；解析力 leapfrog 的 $|\Delta H|$ 步长减半比约3.98–4.00，可逆性约 $10^{-15}$。首轮严格式点零点比较发现常数偏移−288，已保留于[v2 run review](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261120_hmc_force_fd_v2/RUN_REVIEW.md)，v3 将其作为 gauge-independent 加法常数显式处理。该结果只关闭本地 toy action 的CPU导数检查，不验证production action或GPU/MPI。 |

## 2. 必须保留的负结果和状态边界

两态谱反例位于 [`spectral_physical_v1`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/spectral_physical_v1/README.md)：$c_1$ 增至 0.5 时，
spread/$V$ 仍约 0.0058、当前 gate 通过，但短窗 bias/SE 达 32.5。`window_paired_z` 最大约 16.65，较旧的 naive
口径更敏感，但仍只是诊断、没有进 gate。**这证明当前 gate 对共同偏差有盲点，不证明 E0 已认证。**

图示：

![有限窗两态污染反例](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/spectral_physical_v1/spectral_physical.png)

历史 v3 APE 比值 263/233/222 是冻结诊断；execution receipts 状态仍为 conditional-only，不能称为 physical score。
旧 [Kunshan HMC 日志诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_log_archive_diagnostic_v1/README.md)记录 S16T16 的 DONE=900 planned、rounded acceptance=0.972 和45个稀疏 ΔH checkpoints；旧[source-assisted reconstruction](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_acceptance_reconstruction_v2/README.md)只在历史运行使用当前脚本的条件下给875/896=97.656%，并保留分母敏感替代解释。新的 [live archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/README.md)核验了 B/C 两批各200个 SAVED files：路径、ID、trajectory、plaquette、raw SHA 对应 manifest 均逐项相符；两批各有70个共享 checkpoint，accept flag、plaquette、ΔH、累计接受率70/70一致。B 的 DONE=0.977 / planned 1400 唯一对应1368次接受；源码和批处理参数支持在traj1396提前停止，故 source-assisted实际率为1368/1396=97.994%，但没有 run-specific source hash，也没有未记录轨迹上的逐次决定。500/500个raw-file SHA各自匹配manifest；三组重叠payload相同率为100/100、100/100、200/200，解释了跨目录SHA差异为header字节变化。B/C同seed输出不是独立ensemble。详见[身份矩阵与重复payload图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/identity_and_duplicate_payloads.png)及[稀疏HMC图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/hmc_b_sparse_diagnostics.png)。这些归档仍不是完整protocol_v4 F4 receipt：缺每条trajectory ΔH/accept-reject、预声明热化cut及已论证的τ_int/block rule。

### P0b 已关闭：SU(3) determinant-phase 有限边界

旧 90 格扫描用一般 U(3) QR 因子，scalar `phase` 未控制实际 $\arg\det M$。本轮改成左右奇异向量行列式受控的独立新目录，
生成 [126 格 JSON / 图 / 文字诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_projection_domain_v2/README.md)。支持域 63/63
同时通过 unitarity 与 $SU(3)$ determinant 检查，域外 63/63 按策略拒绝；切口两侧与端点的 determinant 相位均已实际核验。
切口外协变通过，精确端点的 7 个协变 outlier 是 principal cube-root 的 $Z_3$ 分支敏感性，单独报告；不要求 branch cut
全局连续。范围仅覆盖条件数策略与声明的三个 scale，不外推到任意浮点范围。

## 3. F4：新 D/E 链质量诊断完成；旧 protocol_v4/B receipt 仍不完整

CPU schema 前置检查由 [F4 synthetic preflight](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_f4_preflight/README.md) 覆盖：合法 synthetic control 只返回 `schema_ready`，15类缺失/篡改输入均拒绝。旧 `protocol_v4` 指向 `S16T16B`，其稀疏旧日志不能补成逐轨迹 production receipt；不得用新 D/E receipt 改写 B 的历史身份。**新独立 HMC 链 D/E 的完整逐轨迹 receipt、manifest/raw payload hash、自相关和图文诊断已经完成**，见本文件开头链接。D 链被选作新版 Wilson 测量输入；因此当前 Wilson 研究不需要再等旧 B 的 trajectory log，也不需要新开 HMC 链。D/E 的 HMC质量诊断仍不认证平衡、拓扑采样、Wilson-loop estimator 或 physical score。

旧 `S16T16B` 的 protocol_v4 receipt 是一项独立历史缺档，不是当前 Wilson 测量的前置条件。只有研究问题明确要求重建旧 B 结果时才追索原 Slurm receipt；若无法恢复，任何新运行都只能作为单独的新证据，不能补写或替代旧 B 身份。届时才适用下列完整记录要求：

本地 toy action 的解析力有限差分与解析力 leapfrog 已由上表所链的独立 CPU 诊断完成，**不再列为待做项**。首轮 `FAIL_TOY_CPU_CHECKS` 来自向量化 action 与标准 $6V$ 显式 action 的常数零点不同；常数偏移为−288且与场无关，v2 review保留首轮记录，v3通过了拆分后的冻结判据。该结果不替代目标 production HMC 的力梯度检查。

- 每 trajectory 保存完整 $\Delta H$、接受/拒绝、plaquette/topological 或既定热化观测量、trajectory ID 和输入/代码 hash。
- 预声明热化切除、分块长度与 $\tau_{int}$ 估计规则；接受率/平均 $\Delta H$ 给有限样本区间，并保留拒绝与异常 trajectory。
- 生产 receipt 必须由实际命令、运行环境、依赖和原始 trajectory 数据生成；缺项标 `NOT_RUN`，不得仅修改 `RunState`。
- 输出独立目录 `results/wilson_loop/hmc_production_<id>/`，至少包括原始 JSON、参数/receipt、失败行和可复查图：
  $\Delta H$ histogram、接受率随 trajectory 的滑动曲线、热化观测量与 plateau/window 诊断；另附带区间的文字表。
- 通过阈值需在采样前声明；如果数据不足或自相关过长，结果标 `INCONCLUSIVE`，不发 physical score。

## 4. 可选 P4：一次只扩一条物理路线

候选路线：stout / improved loop、multilevel、GEVP excited-state control、多个体积或新的 momentum sector。
不要一次堆叠多个变化。先选一个明确假设，匹配硬件、精度、统计预算和总成本，再跑成对对照。

首轮 stout 路线的 [synthetic null / two-state controls](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_controls/README.md)每类 40 datasets：旧 spread gate 在两态 common bias 下 80/80 PASS；已知真值 $E_0$ oracle diagnostic gate 80/80 abstain。80 个 gate decisions 在同一数据集内相关，不能当作 80 个独立样本，该轮仅是小样本 toy 诊断。

随后预注册的[每类 402 datasets 扩样](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_controls_n402/README.md)以 dataset 为统计单位，保留两个 estimator 的 joint outcome。Null 下 false-improvement 为 3/402（CP95 0.154%–2.165%），oracle 任一 abstain 为 4/402（0.272%–2.528%）；common-bias 下 legacy 两者通过 402/402（99.087%–100%），oracle 两者 abstain 402/402（99.087%–100%），未形成改善声明。common-bias 下虽有 28/402 risk-ratio intervals 排除 1，oracle gate 均弃权。CP95 只描述所定义 synthetic event rate，不能推出真实 gate 或物理显著性。

纯空间 stout 的 CPU small-gauge 算符切片已通过：[独立实现与残差表](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_stout_cpu/README.md)在非立方 SU(3) 小场验证 gauge covariance、unitarity、determinant、时间局域、输入不变和 Wilson-loop gauge invariance，最大残差 $4.45\times10^{-15}$；rho→0 极限与坏输入拒绝也有测试。随后已接入[显式非默认 kernel/contract 路径](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_stout_interface/README.md)，默认 APE 输出和 score identity 未变。小场响应表用同一 synthetic field 对比 identity / APE / stout，但只有一个确定性场，没有 ensemble SE/CI、匹配 smear radius 或 matched cost，故不作物理排序。生产测量与 stout/APE 物理对照仍未执行。

### 已完成：known-improvement gate control（CPU 合成）

[冻结方案、逐 dataset 结果、CP95 与图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_known_improvement_v2/README.md)：402 个独立配对数据集，真实合成信号均为 $E_0=0.5$，candidate 噪声振幅为 baseline 的一半（输入噪声方差比精确为 4；风险比只在小噪声下近似为 4）。397/402 数据集两条 gate 均通过；最终改善判据检出 324/402，80.6%，CP95 [76.4%,84.3%]。78 个未检出中，5 个在 estimator gate 弃权，73 个两条 gate 通过但 ratio CI 下界仍不超过 1；一个代表性例的 point ratio=5.31，而 CI=[0.946,10.46]。这显示当前 16-block / 100-outer 配置对该强合成效应的检出率有限，不能据此声称生产功效。

同一批 raw blocks 的 [100 vs 1000 outer-draw 敏感性](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_known_improvement_sensitivity_v1/README.md)给出 323/402 检出，CP95 [76.1%,84.1%]；16 例变为检出、17 例反向变化。故个别界限会移动，但总体约 80% 检出率不是由 100 次 outer quantile 抽样主导；这不是新独立样本，不能与主结果合并。

### 已完成：配置预算与正向效应强度扫描

[runner `p4_power_cost.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/p4_power_cost.py) 的预注册 9-cell CPU 扫描在每 cell 使用 402 个独立 paired datasets、固定 block length=5，扫描 16/32/64 blocks（80/160/320 个配置）和 candidate 噪声幅度比例 0.75/0.50/0.35。逐数据集诊断与趋势解释见 [方案与汇总](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_power_cost_v1/README.md)、[ANALYSIS](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_power_cost_v1/ANALYSIS.md) 和[功效图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_power_cost_v1/power_vs_configurations.png)。

四倍输入噪声方差改善的检出数随预算为 324/402、350/402、369/402；320 configurations/dataset 首次通过预声明的点检出率≥0.90 且 pointwise CP95 下界≥0.85 规则。弱 1.78× 改善检出为 68/402、55/402、46/402，CP95 区间重叠；两条 estimator gates 通过数反而为 386/402、396/402、400/402，故低检出来自 ratio lower-bound 不过 1，而不是 gate 大量弃权。各预算用独立 dataset seeds，非单调点率不能解释为增样本降低功效；该预算比较现已另由 nested-prefix 配对设计复核，结果见下节。各 cell 0 failure；所有区间仅为逐 cell synthetic event-rate 区间，无 family-wise 或物理结论。

第一次实现因读取不存在的 `reference_nominal_window` 使 402 行全部失败，保留在 [v1 RUN_REVIEW](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_known_improvement_v1/RUN_REVIEW.md)，状态已改为 `FAILED_PROTOCOL_FIELD`；未与 v2 数据混用。

### 已完成：nested-prefix 配对预算敏感性

[预注册结果、逐数据集记录与图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/audit_20261119_p4_nested_prefix_v2/README.md)使用每种效应 402 个独立 synthetic datasets；每份数据先生成 320 个配对配置，80/160/320 三档是同一数据的前缀。主关注弱效应（候选噪声振幅比 0.75、输入方差改善 1.78×）：检出数分别 53/402、51/402、55/402；配对差 160−80 为 −0.50 pp（bootstrap CI95 [−4.23,+3.23] pp），320−160 为 +1.00 pp [−2.74,+4.73] pp，320−80 为 +0.50 pp [−3.73,+4.73] pp。区间均跨零，现有模拟不能分辨弱效应的预算差异。图左侧给逐预算 CP95，右侧给同 dataset 的配对差区间。

4× 输入方差改善在 80/160/320 配置下检出 336/402、360/402、364/402；160−80 配对差 +5.97 pp [2.24,9.95] pp，而 320−160 为 +1.00 pp [−2.49,+4.48] pp。按预注册的点检出率≥0.90 且 CP95 下界≥0.85 规则，320 是本次测试中首个达标预算；这不表示 160→320 的边际增益已分辨。8.16× 效应接近检出率上限，预算差区间跨零。全 1206 行无执行失败。结果只测 oracle-anchor 单态 synthetic gate，不含真实 gauge 场、物理自相关、stout/APE 或 GPU 成本；`physical_status=NOT_RUN`。

交付内容：冻结 protocol 和盲测划分；观测量原始表；未收敛/失败样本；窗口与 block-length 敏感性；至少一张对照图
（误差/MC 区间、失败样本可见）或带完整误差口径的数值表。新 estimator 的 gate 必须先用两态污染反例和 null/improvement
模拟验证；不得靠把 `window_paired_z` 加进 score 就声称消除了系统偏差。

## 5. LatticeArena 可扩展部分

- 新观测量或算法接 `OperatorContract` / `MeasurementBundle`，显式声明 gauge covariance、Hermiticity、几何和能力。
- 新测量接 `RunSpec` / measurement plan 与 preflight；GPU 初始化前检查 source、边界、预算、identity 和 stop rule。
- 新评分方法接冻结 `score_spec`、paired comparator 和 `RunState`；物理分数需 execution receipt，诊断分另列。
- 新搜索策略接 `SearchAdapter`，由外部控制总预算和拒绝规则，保存 proposal/失败 trace。
- 新物理任务需要自己的强基线、null/known-signal calibration、blind split 与图表；共享框架不会自动带来统计认证。

## 6. 下一位 agent 的开工顺序

1. **CPU power-vs-cost 与 nested-prefix 配对预算诊断均已完成**：弱 1.78× 效应的 80/160/320 配对预算差区间均跨零；4× 改善在 320 配置达预注册检出率目标，但 160→320 的边际配对差仍跨零。不要再以现有 generator 追加同类数据或调 gate threshold。若后续需要缩小预算差异不确定度，应先说明它会改变哪项预算决策，再预注册更高精度目标和新的独立 seed 范围；同时扫描 block length 与物理自相关结构，并提供 paired-difference 图、逐配置误差区间及失败/弃权说明。
2. **HMC receipt 与 quality diagnosis 已完成，不再等待旧完整日志**：D/E 链 receipt、逐 trajectory ΔH/accept、manifest/raw-file hashes、thermalization trace、自相关和 block-length sensitivity 均有图文；跨链对照也已生成。旧 S16T16B/C 稀疏日志仍不能追溯为逐轨迹receipt，`protocol_v4` 指向旧 B 的历史身份不变。D 链的新版测量 RunSpec 已冻结为 [protocol_d_20261120.json](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/protocol_d_20261120.json)，并绑定输入 manifest 与相关源码 hashes；不要把新 D/E 报告伪装成 B 的 receipt，也不要把预检规格称为测量 receipt。
3. **D0–99 development GPU作业与双 lane 方案审阅均已完成，不重交、不覆盖**：job 128540026 `COMPLETED 0:0`，终态三件套、100/100逐行loops identity和manifest gauge hash/trajectory join均通过。本地副本、A/B/C图文与reference runner报告均已生成（详见文首）。A/B提案按未冻结统计量显示diagnostic pass，C centered/uncentered joint-max均拒绝；这些不一致的开发诊断不能挑选生产门。有限-T Creutz与基态离散静态力两条 lane 的合同见[当前决策记录§0](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/estimand_decision_review.md#0-当前选择两条-estimand-lane-分开交付)；下一位 agent 不重写合同、不追加 family-wise 模拟、不重复 force/power-cost 诊断，也不修改生产 gate。只有研究者审阅确认性参数和污染界并另行授权后，才计划新的测量或验证。
4. **APE/stout development配对风险—成本诊断已完成**：D0–99、20个length-5 blocks、500×500 paired bootstrap的分析和原始draw文件见[报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_paired_diagnostic_20261121/PAIRED_REPORT.md)、[风险—成本图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_paired_diagnostic_20261121/paired_risk_vs_cost.png)及CSV。risk(identity)/risk(candidate)点值约4.84–12.11，但reference自身尚未认证，且这些development IDs已被观察；不能据此称物理改善。Stout候选每配置 `kernel+loop` 均值约87–175s，APE约0.75–1.27s，顺序单GPU运行不构成matched-walltime比较。旧指令“先闭合reference规则后测D120–139”已被双 lane 决策和当前封存边界取代；这些点值仍只是development诊断。20个配置不足时报告`INCONCLUSIVE`，不得读取D100–119 gap或D140–199 shared holdout。
5. 汇总 gate 时并列解释 §2 两态共同偏差、N=402 null/common-bias、known-improvement、独立 cell 的功效—成本扫描、nested-prefix 配对预算结果及 bootstrap-resolution 敏感性；不得合并相互独立的主实验数据。给出独立 dataset 数、通过/拒绝/失败/弃权计数、区间和适用边界。nested-prefix 结果只允许推断当前 synthetic generator 下的预算差异；若用于后续预算选择，需按“点检出率≥0.90 且 pointwise CP95 下界≥0.85”的原规则明确所达档位，不能用它弥补 gate 的共同偏差盲点。生产证据齐全前保持 `physical_score=None` / `NOT_RUN`；数据不足或自相关过长则标 `INCONCLUSIVE`。
6. 本地 toy force finite-difference 检查只认证 toy action；D/E HMC receipts也不认证 Wilson-loop estimator。若后续需要 production-force gradient check，绑定被测 action 源码，在同一左切向约定下提供逐 link/generator 残差热图、步长扫描、最大/中位误差及 Euclidean 边界约定说明。不要重复 toy v3，也不要把新链误称为 protocol_v4 旧 B 结果。

硬件范围说明：新 D/E 链的 production $\Delta H$/接受率和质量图文已经由 Kunshan 完成，不属于当前待办；旧 B `protocol_v4` 的历史 receipt 若要复核，先查原归档，不能用新链补写。D 链 GPU 测量、development 配对诊断、双 lane 理论/统计合同和有限-$N_t$ 热污染审阅均已完成。当前未闭合项是研究者审阅 lane-specific 的确认性 kernel/R/T、精度/多重性与谱/热污染容差，并在另行授权后取得必要的独立测量证据；外部绝对势锚不再是所选两条 lane 的默认前置项。共同偏移的不可识别性仍限制绝对势类声明，family-wise 校准只控制窗口比较族内错误率。P4 CPU synthetic controls已完成；不要重复固定 generator，也不要把合成结果升级为物理验证。

### D-development gate 可执行性检查：`NOT_READY`（2026-11-20 06:31:58 UTC）

**最近一次成功轮询（2026-11-20 08:12:10 UTC）**：job128540026当时为`RUNNING`，`sacct` elapsed=`03:19:37`、End=`Unknown`；stdout已写到cfg26。远端用Python读取provenance确认records为27行，IDs严格连续0–26；`development.commit.json` 的 generation 仍是`dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e`，NPZ/provenance SHA与marker逐字节复核相符，分别为`b9956e9ad303a69068b6d7b15559611c58a7487d92c8a4155c96188f20775f6d`和`7bd9d5cc84acf4f40657b28e443edda991c8d99690de9c9adff1f8020bb5ba45`。stdout末尾cfg26耗时439.91 s。仍缺D27–99共73配置及最终终态收据；A/B/C对照仍`NOT_RUN_INCOMPLETE_DEVELOPMENT`。本轮只读取状态、日志末尾和提交三件套，没有复制或分析不完整前缀，也未访问其他split；**样本不完整，故不产出生产诊断图或score**。以下表保留06:31:58 UTC的详细检查快照。

**轮询边界（2026-11-20 08:34:16 UTC）**：本机没有`squeue`，经当前 `sshmini` 连接的远端也返回`command not found: squeue`；因此没有获得新 job state / elapsed / stdout 进度。08:12:10 UTC 的快照是最后一次已验证状态，不应视作当前状态。本轮未提交、重启作业、复制文件或读取不完整测量前缀；下次应在可用的 Kunshan Slurm 环境只读刷新该既有 job。

**历史稳定快照（2026-11-20 09:54 UTC）**：经 `ssh kunshan` 只读刷新，job 128540026 为 `RUNNING`，elapsed 05:01:50、End=`Unknown`；提交 generation=`dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e`，稳定前缀40个配置 IDs 0–39。NPZ SHA=`ffd873c83740bdb9877a60ff32e90a79cc01e537fa9c41c587a4bfb1e53a9070`，provenance SHA=`23717dae299a580b157acf3d41b38aadd2c21f09903c52aa3afbe83fdbe1e44d`，loops SHA=`db03a21a41b016845ca8d38b1c21e5b185b27992a77004f2e2711bf2cecb2568`；三者匹配该时点 marker。此历史前缀不再用于当前进度或分析。

**历史稳定快照（2026-11-20 10:17:57 UTC）**：经 `ssh kunshan` 只读刷新，job 128540026 仍为 `RUNNING`，`sacct` elapsed 05:25:36、End=`Unknown`。远端提交 generation=`dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e`、split=`development`；marker 读取前后未变，NPZ shape=`(44,7,4,5)`、IDs及provenance records严格连续0–43、loops全有限；44条逐行 loops hash 均匹配数组对应行。NPZ SHA=`3036feeb8f79cefbdeeb12c9f4c4e20c980c893eeee9fe60451c91c258288809`，provenance SHA=`12af4e470d4425e936183375bb1ab4d087bb24d522eb40b31ba8dc35de36c9b7`，loops array SHA=`ce3abb1cc265d6365c372448a024785b9dca079022f02cf97d6df7b80870e3d5`均匹配 marker。只核验该稳定提交，不分析增长中的非提交前缀；仍有56个配置未提交，故不做 gate、score 或统计结论；未重启/提交作业，未读 raw gauge 或其他 split。

**历史稳定快照（2026-11-20 10:28:46 UTC）**：job 128540026 仍为 `RUNNING`，`sacct` elapsed 05:36:19、End=`Unknown`。同一 generation 的稳定提交为 IDs 0–44 共45行，shape=`(45,7,4,5)`；逐行 identity/loops hash、marker 前后稳定性和有限性检查全部通过。NPZ SHA=`ae3e0d9e1e40c587224abc6d9c4c3223d345e37f84346d85e1bcd95f97ad9e5e`，provenance SHA=`816ee2355a78d6cc83a0b7ff14280613c9aa6a2a891bd4d8c0e21c96e832c674`，loops array SHA=`9b4a26cb9ce9d40f1197d9cd6cdb2d06ef9df6f8f6613e73591e012ffd5a6c84`均匹配 marker。只读验证没有分析未提交前缀；剩余55个配置，故不计算 gate/score或统计结论，也未读 raw gauge 或其他 split。

**历史稳定快照（2026-11-20 10:37:14 UTC）**：job 128540026 仍为 `RUNNING`，`sacct` elapsed 05:44:50、End=`Unknown`。同一 generation 的稳定提交为 IDs 0–45 共46行，shape=`(46,7,4,5)`；逐行 identity/loops hash、marker 前后稳定性和有限性检查全部通过。NPZ SHA=`a9d8ec9b8c8b71bbb428a2743c4cc434cf4458448a81fefbad6eb864b97689aa`，provenance SHA=`4de2a831899fd28eb7bc0e818d4f14039856af816a1120ca06b8df011863d490`，loops array SHA=`53ae16975e065fa0f946c4de8814b61274ddf447f52330fe8303399b28da457e`均匹配 marker。只读验证没有分析未提交前缀；剩余54个配置，故不计算 gate/score或统计结论，也未读 raw gauge 或其他 split。

**历史状态表（2026-11-20 10:51:53 UTC）**：该次只读获取既有 job 状态及 D-development 三件套；未读 raw gauge、gap/embargo、validation 或 shared holdout，没有重跑 GPU，也没有分析不完整前缀。

**历史状态表（约 2026-11-20 11:21 UTC）**：job 128540026 仍为 `RUNNING`，elapsed `06:28:47`、52个配置已提交。该次只读获取既有 job 状态及 D-development 三件套；未读 raw gauge、gap/embargo、validation 或 shared holdout，没有重跑 GPU，也没有分析不完整前缀。

**历史状态表（约 2026-11-20 11:44 UTC）**：job 128540026 仍为 `RUNNING`，elapsed `06:51:32`、55个配置已提交。该次只读获取既有 job 状态及 D-development 三件套；未读 raw gauge、gap/embargo、validation 或 shared holdout，没有重跑 GPU，也没有分析不完整前缀。

**历史状态表（约 2026-11-20 11:49 UTC）**：job 128540026 当时为 `RUNNING`，elapsed `06:56:38`、End=`Unknown`。该次只读获取既有 job 状态及 D-development 三件套；未读 raw gauge、gap/embargo、validation 或 shared holdout，没有重跑 GPU，也没有分析不完整前缀。

**历史状态截面（约 2026-11-20 12:22 UTC，已被文首更新取代）**：`sacct` 显示 job 128540026 仍为 `RUNNING`，elapsed `07:30:03`、End=`Unknown`。随后约 12:23 UTC 完成了最新三件套与逐行 identity 核验，稳定前缀为61/100；没有读取 raw gauge 或其他 split。

纯计算函数[reference_gate_diagnostic.py](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/reference_gate_diagnostic.py)本身仍只接收内存数组，不负责身份或 split 检查。新增[reference_gate_runner.py](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/reference_gate_runner.py)为文件级 fail-closed 前端：只接受完整 D-development 0–99 三件套，核验 frozen protocol / 源码 hash、generation、commit marker、NPZ/provenance bytes、ID顺序、逐行 loops hash、shape/finite、identity kernel、manifest hash 声明，以及每行唯一 trajectory ID 和 gauge SHA-256 字段；调用check_resume(..., verify_gauge=False)，不重新读取 manifest 或 raw gauge。不完整前缀会在创建输出目录前拒绝。真实D0–99的A/B/C development参考诊断已运行，结果见文首；该输出仍是proposal-only，不能作为生产门或physical score。

完整事务通过后，runner已在新目录生成 receipt、bootstrap index原始矩阵/hash、逐对比CSV、失败/弃权CSV、A/B/C决策表、参考势/配对差图、z热图、joint-max图及REFERENCE_REPORT.md。真实D0–99输出均标development_diagnostic_only / PROPOSAL_NOT_FROZEN，production_score=null；runner报告说明共同偏差盲点、未做family-wise calibration、未重读raw gauge。synthetic fixture定向测试仍为26 passed，只验证runner拒绝/产出边界；真实D结果另见文首报告。

### 16:22 UTC执行前缺项表（历史快照；后续均已在文首说明中完成）
| 必需项 | 历史观测（16:22 UTC稳定bundle；已由文首终态更新） | 当时缺项/条件 |
| --- | --- | --- |
| job 128540026 终态 | 16:23 UTC仍RUNNING，elapsed 11:31:08；93/100已提交，stdout到cfg92 | 等待既有job终态并记录最终State/ExitCode/End/full walltime与完整日志；不得重复提交 |
| development.npz | 16:22 UTC snapshot shape (93,7,4,5)、IDs 0–92连续、loops全有限；SHA=5bb5dbb0d3c96da98b8dfeb3f5c6e29f1b55d03d568017c796668209bc44d012 | 需完整shape (100,7,4,5)、IDs严格0–99；尚有7项 |
| development_provenance.json | 93条记录与NPZ IDs对齐，逐行loops hash通过、manifest raw SHA / hmc_trajectory 93/93匹配且唯一；SHA=8685438057d322f9f61758854109ce07112c1fa6379fd202cd51f90b56721261 | 终态复核剩余7条与raw SHA / trajectory字段；本轮没有重读raw gauge |
| development.commit.json | generation=dd38c39f21982307c5abc2d5093b93c2aa12ef8848d6f9136519b1f8054b619e；NPZ/provenance/loops hashes均匹配，marker SHA=a046d77f8eaef995d832e85edb14c0e5e9e921761af89b19075c8cf01752abe6，loops SHA=edf360c0dde75b63b436ec686591a8126f8c194ebd16124d7c76bc3d0879e2ce | 终态再次校验同一generation、marker、逐行hash与冻结身份；早期61行快照差异仍待解释 |
| 冻结身份 | check_resume(..., verify_gauge=False)返回93；generation、5项测量依赖、manifest identity、IDs/records/逐行loops hashes通过；93条trajectory IDs唯一 | 终态仍需运行同一只读检查并将receipt与完成输出绑定；不重读raw gauge |
| 本地公开 dev 副本 | results/wilson_loop/s16t16d_development_20261120/ 不存在 | 只在远端终态且三件套核验通过后复制development三件套与job日志；不复制raw gauge或其他split |
| A/B/C development数据诊断 | 均为NOT_RUN_INCOMPLETE_DEVELOPMENT；该16:22 UTC历史表截面为93/100 | 完整100行及终态审核通过后，生成development-only诊断图表；不改变生产门、不报physical score |

远端既有输出目录：`runs/wilson_production_d_20261120/results/wilson_loop/s16t16d_development_20261120/`；既有日志：`runs/wilson_production_d_20261120/logs/wilson_d_development_128540026.{out,err}`（均相对远端LatticeArena根目录）。

下一位可执行的前置条件清单：


1. **已完成**：既有job 128540026终态、100/100三件套、逐行loops identity、manifest join与轨迹唯一性已核验；开发事务副本和日志已归档。较早61行aggregate hash差异保留为未解释历史异常。
2. **已完成**：本地三件套校验通过100行/7核/4R/5T、ID顺序、generation、marker、source identity与逐行hash；没有重读raw gauge。
3. **已完成**：reference_gate_runner在真实development数据上生成A/B/C诊断表、失败表、bootstrap索引与三张图；proposal未冻结，生产score为null。
4. **已完成**：APE/stout配对风险/成本CSV、500×500原始draw和风险—成本图文已生成；效应边界和2个无效outer draw均已说明。
5. **CPU 方法学已有新进展，生产数据仍锁定。** §9共同偏移不可识别性、§10代数负控，以及[D0–99 force数据探索](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/development_force_diagnostic_20261121_v1/README.md)均已完成；不要重复固定toy或同一D0–99 force图。用户已选有限-T Creutz和基态静态力；下一步分别冻结有限-Tχ统计比较，以及f₀的有限-T/离散化污染控制、比较族、多重性和失败/弃权状态。若有一项新合成DGP校准会改变未来协议选择，先写预注册方案和图文覆盖/功效目标；不要重复已完成的固定generator。绝对势外锚仅作历史参考，不再是当前lane的前置项。未经protocol审阅和授权，不读D120–139、gap或shared holdout，也不提交新GPU job。

### 2026-11-21 补充：基态静态力的谱污染敏感度界（解析，未拟合）

[推导、适用条件与敏感度图](../../results/wilson_loop/ground_state_bound_20261121_v1/README.md)从正谱展开得到 `g_R(T)=log[(1+rho_R(T))/(1+rho_R(T+1))]`，以及有限-T Creutz 相对基态离散静态力的界 `|chi-f0| <= log(1+Q exp(-DeltaE_min T))`。图扫描的 Q 与能隙仅是示意输入，不是从 D 数据拟合或推断；脚本不重读 D0–99，更未访问 D100–199。4个时间切片共14,884个确定性格点；本轮跨任务 focused tests 26 passed（其中 Wilson 界模块7 passed），图和 artifact hashes 已核验。

这项解析界推进的是识别与方案设计，不认证当前基态力：它要求正的前向谱及可辩护的 overlap 总界/能隙下界；`Nt=16` 的热绕行贡献另需模型或上界。原先“下一位 agent 冻结 R/T/比较族”的建议已由用户要求保持未冻结所取代；有限 `N_t` 迹表示、误差分解和停止规则现已完成，见[专门报告](../../results/wilson_loop/finite_nt_thermal_bound_review_20261122/README.md)。若热绕行界不可识别，标 `GROUND_STATE_FORCE_UNCERTIFIED`，不得把有限-T结果重命名为基态结果，也不打开验证/holdout。两条 lane 的样本相关性需在后续联合报告中保留。
### 本轮补充：snapshot 来源在仓库内不可追溯

`results/wilson_loop/hmc_quality_v1/manifest_snapshot.json` 命中 `.gitignore` 的 `results/` 规则、未被 Git 跟踪，生成脚本无法从仓库追溯；但 raw-byte identity 已由 live audit 独立闭合：snapshot 的 200 个 hash 与远端 S16T16C raw-file SHA 200/200 相同，首 100 个虽与主 manifest 的完整文件 SHA 不同，但 header 后 payload 100/100 相同。该旧 snapshot 的生成命令/receipt 仍不可追溯；这不影响新 D/E 链已有的独立 receipt、逐轨迹数据和输入 manifest，也不阻塞 D 链 Wilson 测量。除非研究问题要求复现旧 `hmc_quality_v1` snapshot，否则不要重复追索 gauge bytes 或猜 hash convention。

**原始字节复核与状态记录（2026-11-20）**：远端只读 live audit 已证实 snapshot 的200项 hash 与 S16T16C 实际 raw files 逐项对应；主100项 manifest 与 snapshot 的前100项 hash虽0/100相同，但两边各自都与实际 raw file匹配，且header后payload 100/100一致。GEVP200测量 provenance 另有180/180条raw SHA匹配 S16T16C；Pion旧pilot有90/90条raw SHA匹配 S16T16。见 [live archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/README.md)。原 RunSpec 中的 GPU smoke 与 IDs 0–99 development 测量已启动；smoke已通过。job **128540026** 在06:31:58 UTC的进度（cfg0–12，共13/100）为历史截面，最新状态见上方轮询段。完整收据到位后只做development的A/B/C gate提案可执行性对照与APE/stout诊断，不选择或冻结生产门。当前授权不包括D IDs 120–139 validation；提案诊断不授权打开该split。交付逐配置能量/风险与 block-bootstrap 区间、reference/window 图、失败/弃权表、风险—walltime 图和解释文字。D IDs 100–119保持 gap，D IDs 140–199继续封存。D/E HMC逐轨迹 receipt 与质量图文已完成，不再把它们列为待办；physical score仍为`NOT_RUN`。

### 2026-11-26 共享 evidence schema v2 的 Wilson 接线要求

PR #5 的共享 gate 已使用 evidence-envelope v2。review 元数据要求 `reviewer_role_claim="independent"`、scope/receipt hash 与 `independence_claim_sha256`；这些字段只能索引审阅声明，不能认证 reviewer 身份、无利益冲突或真实独立性。为使 PR #6 可基于 `main` 单独检查，本 PR 携带 shared gate 的最小 runtime 和 schema tests，并由 Wilson-owned adapter 调用；Pion task adapter/诊断仍单独留在 PR #5。该时间点 task adapter 尚未接入逐字节门；2026-11-26 后续条目记录了 C/F 默认 byte-gate 接线，但真实 RunSpec/source reader 仍未连接。

- **C lane / finite-T Creutz：**单独绑定 stout `R=2,T=5` 主点、四个正 loop means、同一 saved-configuration chain 与归一化 map；要求对应 multiplicity、precision 和 inference receipt。现有 synthetic coverage 显示在长相关情景下常用 bootstrap/HAC 未保证名义覆盖；没有独立 gap/TV 或新覆盖校准时不得把旧 D0–99 bootstrap 升成 confirmation interval。
- **F lane / ground-state force：**单独绑定 `R_mid=2.5` 离散力 estimator、正 reference-force simultaneous lower bound、3×3 GEVP/operator provenance、matched `N_t=32` thermal evidence，以及 q/h/x + spectral-model error 经 8-corner stencil 后的 `a_s*a_t*F` 力级包络；统计、谱/热/mixed/model 项保持分立 receipts 与 family allocation。
- **负例与状态：**C/F chain、kernel、split、loop/force unit 或 source hash 串用；non-independent/self-review role；缺 independence-claim hash；任一 planned fit/window/corner 未运行；C loop positivity 或 F positive-reference lower bound 不成立；q/h/x 仅有单 loop 原始界而没有传播后的 force-unit 界。RunReceipt 逐项计 planned/valid/failed/abstained；完整元数据最多到 `draft`，缺证据则 `abstained`。

目前 C lane 独立覆盖/依赖收据与 F lane 独立谱、正 reference-force、`N_t=32` 热污染和 propagated-error receipts 都未提供。此接线说明不授权 GPU 或打开 gap、validation、shared holdout；维持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED` 与 `physical_score=null`。图文交付仍须给出 lane 分离的数据流、错误预算图或逐步骤文字及完整分母。

文字流程：`C: 同一配置上的四个正 loop means -> 有限-T Creutz 与预注册区间/精度门 -> 覆盖与依赖 receipt -> C lane 独立结论或 ABSTAIN`；`F: 3×3 GEVP + matched Nt=32 -> f0 正下界 -> q/h/x 与谱项通过 8-corner stencil 传播到 a_s*a_t*F -> 合计统计/系统误差门 -> F lane 独立结论或 GROUND_STATE_FORCE_UNCERTIFIED`。两条 lane 共享样本时保留相关性，但各自不能替另一条提供证书。

本轮与 Optimize 一起复跑 `tests/test_optimize*.py tests/test_wilson*.py`：**184 passed**。这是 CPU 软件/合同回归，不覆盖 C/F 生产测量、独立污染界、确认区间或 physical score。

PR #6 当前的 `apply_evidence_bundle_gate`：C lane 可将四个 loop/source/coverage receipts 组成一个原子 bundle；F lane 可将 GEVP、reference-force 与 q/h/x/thermal/spectral receipts 组成另一 bundle。C、F 是 co-primary estimands，adapter 维护 lane-specific RunState/denominators，不能让一条 lane 的 draft 代替另一条；链身份不同仍不构成独立性证明。

### 2026-11-26 Wilson C/F task adapter 接线与剩余边界

当前 PR #6 携带共享 evidence schema v2 的最小实现，并将 gate 接到 [`evidence_adapter.py`](evidence_adapter.py)；C 与 F 各自使用独立 envelope、receipt、统计预算和 RunState。Pion task-specific adapter/诊断仍单独留在 PR #5：

- `apply_wilson_creutz_gate` 固定 C 为有限温 `chi_stout(R=2,T=5)`。它绑定四个 paired loop means、`R/T/kernel/sign` map、coverage/dependence/authorization/review hashes；检验 3×10,000 = 30,000 个 length-2/5/10 bootstrap draws、invalid draw 比例 `<=1%` 及 dimensionless hull half-width `<=0.02`。数值 precision 通过仍只到 draft，不证明 coverage。
- `apply_wilson_force_gate` 固定 F 为 midpoint `R=2.5` 的 stout-minus-identity 基态力。它将 force interval 与正 reference-force 下界绑定在同一 paired chain；另外绑定 3×3 GEVP、excited `q`、matched `N_t=32` thermal `h`、mixed `x`、spectral-model truncation 与 8-corner propagation。分母要求 30,000 个 force interval draws、30,000 个 reference draws、36 个 GEVP fit variants、28 个 simultaneous systematic cells 和 1 个 matched-`N_t=32` receipt。四个 force-unit 系统项分别受 1.5%、1.5%、1.0%、1.0% 上限；系统合计 `<=5%`、统计 half-width `<=5%`、合计线性误差 `<=10%`，且 reference-force simultaneous lower bound 必须为正。

文字流程：`C calibration split -> 四个 loop means -> paired 30k bootstrap / L=2,5,10 hull -> 1% invalid + 0.02 precision 检查 -> C draft/abstain`；`F calibration inputs -> 3x3 GEVP + Nt32 thermal -> q/h/x/model 28 cells -> 每个角点传播到 a_s*a_t*F -> reference positivity + 5/5/10% budget -> F draft/abstain`。两个 lane 的 samples 可以相关，adapter 不从不同 chain ID 推断独立，也不让 C 的有限温 Creutz 结果替代基态力。

本轮 synthetic positive fixture 的可复查分母为：C `four_required_loop_means=4/4/0/0`、`paired_bootstrap_draws=30000/30000/0/0`；示例 hull `[0.09,0.11]`、half-width `0.01`、invalid `0`。F `force_interval_draws=30000/30000/0/0`、`positive_reference_draws=30000/30000/0/0`、`gevp_fit_variants=36/36/0/0`、`force_systematic_cells=28/28/0/0`、`matched_nt32_thermal_receipts=1/1/0/0`；示例正 reference lower bound `1.0`，四项 propagated force bounds 为 `.01/.01/.005/.005`，statistical half-width `.03`。这些全是 metadata/summary fixtures，非 Wilson measurement 或物理污染界。C/F adapter 专项 `5 passed`，与 Optimize adapter 合计 `10 passed`。

通用字节身份前置由 [`core/source_integrity.py`](../../core/source_integrity.py) 的 `verify_source_bytes` 提供；共享 `apply_evidence_gate_with_source_bytes` / bundle variant 会在 metadata gate 前核验调用方逐项映射的 root 内相对路径，完整报告每个 planned 文件的 valid/failed/abstained。临时文件专项 **6 passed**，shared gate 集成用例另计。当时 Wilson task adapter 尚未接入 source-byte wrapper；随后 2026-11-26 更新已将 wrapper 接入 C/F gate，但生产 RunSpec/reader 尚未提供真实 source path map。digest 只支持当前读到的字节匹配，不认证生产来源、授权、独立性或后续不可变性。即便 byte gate 完整也最多到 `draft`。

**继续工作：**独立 reviewer 仍须复核 C 依赖/coverage 方法、四 loop 符号与 paired inference，以及 F 的 `q/h/x` 物理定义、GEVP/热态适用条件、角点传播和系统项相关性/重复计数；软件侧需将 source-byte gate 接入实际 reader/RunSpec，并核对每个 lane 的期望 hash 与所读文件清单。实际 manifest、loop/GEVP/thermal 原始 bytes、独立 coverage 与 contamination receipts、授权收据尚未提供。故当前不重跑 Wilson 测量、不打开 gap/validation/holdout/confirmation、不做 GPU/QUDA，维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。真实诊断仍须附图或可复查文字，并按 lane 报告 planned/valid/failed/abstained 与失败原因。


### 2026-11-26 Wilson C/F task adapters 的 source-byte 默认门

本次把 shared source-byte wrappers 接入 C 与 F 两个 Wilson task gate。C 单 envelope 接受 `source_root + source_paths`；F 六路 bundle 接受同一 root 下按 route 区分的 `source_paths_by_envelope`。默认 `require_source_bytes=True`，缺 root 或 map 即使 metadata 摘要齐全也 abstain；只有 synthetic tests 显式传 `require_source_bytes=False` 且没有 source 参数时才使用 metadata-only 路径。给出部分路径时 wrapper 对 C 所有注册的 source-hash 项、F 所有 route 的注册 source-hash 项逐一计数；缺路径/文件是 abstained，hash mismatch/越界/read failure 是 failed，所有文件匹配才交给 shared metadata/receipt gate。完成仍只到 draft。

文字流程：`C 四 loop means + dependence/coverage/review/source hashes -> C map/precision gate -> root 下逐文件字节核验 -> C draft 或 abstained`；`F 六 route envelopes + force/GEVP/thermal/systematic receipts -> force-unit 与 28-cell 预算 gate -> 六 route 的 source hashes 展开成 planned 文件 denominator -> 原子字节核验 -> F draft 或 abstained`。逐 route 文件清单必须由真实调用者提供，adapter 不搜索 production tree，也不推断 chain 独立性。

新增 C 与 F 默认缺路径拒绝测试；缺路径时 source-file P/V/F/A 为 C `8/0/0/8`、F `53/0/0/53`。C 正向映射 8/8 文件有效，篡改 common receipt 后为 `8/1/7/0` 并 abstain；F 六路正向映射 53/53 文件有效，篡改 common receipt 后为 `53/6/47/0` 并原子 abstain。Wilson adapter suite 为 **9 passed**，Optimize/Wilson adapters 与 shared evidence/source-integrity tests 合计 **44 passed**；整个 checkout CPU suite **276 passed**，Optimize/Wilson test 文件组合 **202 passed**。目前没有真实 Wilson 路径映射，task adapter 的可用 C/F source 包仍未提交，因此这些 CPU fixtures 不是 production receipt。SHA-256 一致不认证 digest 来源、物理语义或审阅独立性，也不锁定读完后的文件。

下一步接线应让 C loop reader 与 F GEVP/thermal/force reader 在同一输入清单上产出其真正读取的路径和 hashes，再验证每个 receipt 文件与 reader 文件完全一致，保留 planned/valid/failed/abstained 和失败原因。独立 reviewer 仍需确认 C 依赖与 coverage、Creutz 符号/index、F 的谱/热污染定义和角点 force-unit 传播。没有获授权的真实 calibration files、独立 dependence/coverage receipts、matched-`N_t=32`/GEVP 污染界及 positive reference-force 时，不测 GPU/QUDA、不打开 sealed/confirmation 数据；状态仍为 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。


### 2026-11-26 Wilson 生产读入器目标盘点

只读检索当前 PR #6 checkout 后，没有找到 `tasks/wilson_loop/measure.py`、Wilson `protocol_d_*.json` 或 `measurement_input_manifest` 实现；当前 task-owned 实现是 lane contract、结构/诊断脚本和 C/F evidence adapter，没有接入所选 C/F measurement 的 live reader。历史 TODO/归档记录中的 reader、RunSpec 或远端任务不能据此视为当前 checkout 可调用的入口。故 source-byte API 目前只接受调用方显式给的路径，尚不能证明这些路径就是 C loop、F force、GEVP/thermal 计算真正读取的文件。

文字诊断：`当前 checkout: protocol/lane contract + archived diagnostics + adapter -> no selected-lane reader -> no production file map -> C/F remain abstained`。后续先补一个冻结、可审查的 C/F source reader/RunSpec：在读取前做 split、hash、geometry/action/kernel 和授权 preflight；同一 read transaction 产出所读文件清单、manifest/receipt hashes 与 source paths；随后才调用 task adapter，并以 CPU fixture 测试 reader/gate 清单一致、缺文件、篡改、split 拒绝和完整分母。当前代码盘点没有读取任何 gauge/loop/GEVP/thermal 数据，物理文件分母 `0/0/0/0`；没有启动 GPU/QUDA。该软件入口完成也不会补出独立 coverage、q/h/x bounds、正 reference-force 或 physics review，状态继续保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 C/F source snapshot 与 reader 分支核对

shared [`core/source_integrity.py`](../../core/source_integrity.py) 现提供有界 `capture_source_snapshot`，Wilson C 单 envelope 与 F 六路原子 bundle gate 可接收同一批 immutable snapshots。任务 reader 可先从 snapshot 的 `read_bytes(name)` 解析 loop/force/GEVP/thermal 数据，再将同一 snapshot 交给 gate；后者会重算保留字节的 SHA-256，并在结果写 `read_mode=immutable_snapshot`。默认捕获总量最多 64 MiB，超限文件不进入 snapshot，按 failed 处理；大 gauge field 仍需受审的流式 reader，不能提高上限来掩盖内存预算。

文字流程：`selected C/F source map -> read once into bounded snapshot -> C: parse four paired loops / F: parse force + GEVP + Nt32 receipts -> route-specific metadata/budget gate -> same snapshot byte gate -> lane draft or abstain`。合成负控在捕获后改写原路径，C 仍核验 `8/8`，F 六路仍原子核验 `53/53`；缺文件保持 planned，不能因其它 route 通过而部分 draft。PR #6 聚焦 shared/Optimize/Wilson adapter suite **52 passed**、完整 CPU suite **284 passed**；这些不是生产 gauge/loop/GEVP 输入。

此次 Git 核验还发现另一条本地历史分支 `fork/dianjun@54f0e97` 有 `tasks/wilson_loop/measure.py` 与 `protocol_d_20261120.json`；当前 PR #6 HEAD 不含它们，而且该分支携带大量与本 PR 无关的代码和结果差异。故“当前 checkout 没有 reader”仍准确，但不能写成“本地 Git 中从未存在 reader”；也不把整条分支或 D protocol 直接并入已选定的有限-$T$ Creutz / 基态力 lane，因为其中测量窗与方法未逐项对齐当前合同。

仍未完成的具体软件工作：审计是否能最小移植 `measure.py` 所依赖的 NERSC/identity/kernel 模块；不得绕开新 lane contract，且要把当前 C 的 `(R=2,T=5,stout)` 与 F 的 `R_mid=2.5` stencil 映射到同一 snapshot reader。加入 reader 实际解析对象与 receipt summary 的一致性测试、split/hash/action/kernel 拒绝、C/F planned denominator 和 route 原子失败图文，再由 reviewer 独立核验 Creutz 符号与 F 的谱/热污染定义。没有独立 coverage、matched-$N_t=32$、正 reference-force 与 q/h/x receipts 前不重测/不解封数据；保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 C-development 读入器接入 immutable snapshot

现有 [`c_lane_open_development_diagnostic.py`](c_lane_open_development_diagnostic.py) 的 pinned D-development 读入器现在将验证逻辑拆为“路径捕获 / snapshot 捕获 + 同一 bytes parser”两层。snapshot 模式只接受 `development.npz`、`development_provenance.json`、`development.commit.json` 三项显式命名输入；复核固定 D0–99 generation、NPZ/provenance/loop hashes、R/T 轴、周期边界、`stout_rho0.1_n5` 参数、依赖指纹、轨迹 ID 和数组有限性。`run(..., source_snapshot=...)` 可将这份 snapshot 直接交给原 diagnostic 与出图流程，且输出 protocol 记录 `read_mode=immutable_snapshot`，捕获后改写磁盘原文件不会改动分析输入。

文字流程：`三项已开放 D-development transaction bytes -> pinned hash/generation/split/kernel/action preflight -> 解析 loop[ID,kernel,R,T] -> 选 stout kernel -> 四 loop paired Creutz + block-length hull -> CSV/PNG/README，仍标记 RETROSPECTIVE_DEVELOPMENT_ONLY_NOT_CONFIRMATION`。新增 synthetic tests 覆盖完整解析、原路径覆写、额外 split 拒绝、交易项缺失、图文产物和 no-clobber；Wilson C/reader/lane 聚焦 suite **29 passed**。end-to-end fixture 的输入分母是 source-file `3/3/0/0` 与 synthetic configuration `100/100/0/0`；小型测试用 `24×3=72` 个 bootstrap draws，仅检查代码流和 artifact，不代表已校准的生产精度。当前真实物理输入读取分母仍为 `0/0/0/0`，没有运行这份历史 D0–99 data bundle，也没有 GPU/QUDA。

这关闭的是**开放 development diagnostic 的 same-bytes reader**，不是 C-lane calibration reader：pinned D0–99 是已观察的 retrospective development，不满足 calibration split 和独立 coverage 证据要求。此段记录时 F 还没有 snapshot reducer；后续已增加已拟合 GEVP support receipt 的 q reader 和 force-summary v2 reader，但仍没有 raw correlator/3×3 GEVP、thermal `h` 或 mixed-sector `x` reader，真实 F bounds 仍没有从物理 reader 派生。后续 C-calibration reader 已从同一 snapshot 重算并核对 interval summary，再将结果送入 C gate；仍待受审 production exporter/schema 的符合性、依赖/coverage receipts 和独立 reviewer。不得把 D0–99 diagnostic 升为 confirmation；继续保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，gap/validation/holdout/confirmation 数据封存。

本次在同一 bytes parser 中又补了两项 preflight：NPZ 内 `protocol_hash` 必须等于捕获 provenance protocol 的 canonical fingerprint，选取 C-lane loop 前要求整个 loop tensor 有限。此前只验证 transaction 中记录的 source hash 和 loop-array hash；现在再显式检查 provenance 与测量载荷的协议关联以及非有限值。对应 synthetic snapshot regression 已包含路径覆写、协议/transaction 拒绝、绘图产物和 no-clobber；它仍是 fixture，真实 D measurement 本轮未读取，生产 C/F adapter 仍不接收此 retrospective reader 输出。

随 PR #6 更新重跑的完整 CPU suite 当前为 **295 passed**；其中 Wilson source-snapshot reader regression 只使用测试构造的 bytes/合成 loop tensor，不读取归档的实际 D0–99 NPZ。此数是软件回归证据，不关闭 C coverage/calibration 或 F ground-state-force 证据门。


### 2026-11-26 F force summary 的 immutable-snapshot 代数读入器

新增 [`force_summary_reader.py`](force_summary_reader.py)，把旧 F gate 中“调用方提供 `force_summary` 数字、gate 另行查同名 SHA”的间接关系收紧为一条可复核数据流。初版只接受 `wilson-f-force-summary-input-v1`；该历史 schema 已被下文的 v2 顺序校验取代。reader 要求六个 F route 的 `SourceByteSnapshot` 都捕获同一份 summary bytes；解析时拒绝重复键、NaN/Inf、额外/缺失字段、错误单位、负值和错误 corner 形状。输入给出 `q/h/x` 各自 2 kernels × 4 corners 的非负 dimensionless bound，以及外部提供的正 reference-force 下界、statistical halfwidth、model-truncation bound 和无效 draw 计数。reader 用现有 [`force_budget.py`](force_budget.py) 重新计算 `Σ log(1+q)`, `Σ log(1+h)`, `Σ log(1+x)`、四项 systematic 总和与 statistical + systematic 总界，再把派生 summary 与同一 snapshots 交给 F evidence gate。

文字流程：`六路 immutable snapshots -> 6/6 同一 force-summary bytes -> strict schema/unit/shape check -> 2×4 q/h/x -> force-unit log1p propagation 重算 -> 对照现有 F gate thresholds/receipts/source hashes -> draft 或 abstain`。新增测试用合成 summary 确认 snapshot 捕获后磁盘文件被覆写仍使用原字节；source-file denominator=`53/53/0/0`，summary-route denominator=`6/6/0/0`，`physical_score=null`。q/h/x 单项、model、statistical 和总界都从 fixture 明确的输入重新计算；错配一个 route 的 summary hash会 `ABSTAIN`，错误 corner 维度也会 `ABSTAIN`。Wilson evidence adapter suite **11 passed**，PR #6 全仓 CPU suite **297 passed**。

此 reader 只校验确定性的角点到 force-unit 传播；并未从 raw Wilson loops 重建 force interval 或 positive reference，也未从 3×3 GEVP/overlap、matched-`N_t=32` 或 mixed-sector 数据推导 q/h/x。输入中的谱界、正 reference、statistical halfwidth 和 model truncation 仍是待独立来源支持的假设/摘要；成功最多到 `draft`，不认证摘要来源、reviewer 独立性或物理 bound。当前实际输入 planned/valid/failed/abstained=`0/0/0/0`，没有读 gauge/loop/GEVP/thermal bytes，没有 GPU/QUDA。

下一软件阶段应让 reviewed GEVP/thermal parsers从同一 snapshot 产出可追溯的谱、overlap、finite-`N_t` 和 mixed-sector quantities，再由明确的物理公式推导 q/h/x corners；对 force/reference bootstrap draws 也要从固定 `R=2,3`、`Rmid=2.5` stencil 同源重算 summary，而非接受调用方 summary 数字。需配 spectra/residual 与污染边界图或完整文字诊断，并逐项报告 planned/valid/failed/abstained。没有这些真实 calibration receipts、独立物理 review、positive reference-force 和数据授权前，继续保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED` 与 `physical_score=null`；C finite-T Creutz lane仍独立。


### 2026-11-26 C-lane calibration 的同字节区间重算

新增 [`c_lane_snapshot_reader.py`](c_lane_snapshot_reader.py)，与既有锁定 D0–99 的 retrospective reader 分开：新入口只接受明确命名的 `C-calibration` snapshot，先核对 manifest、measurement NPZ、interval-summary 三种同源字节的 SHA-256，再校验 calibration split、16⁴ Wilson β=6、周期边界、R/T 轴、kernel 参数、manifest→NPZ 关联、递增 configuration IDs 与有限 loop tensor。它从 captured NPZ 选 `spatial_stout_rho0.10_n5`，按当前 C 合同的四个 loop means 与符号计算有限温 `χ(2,5)`，复用已有圆形 moving-block bootstrap，在 L=2/5/10 上用同一 draw indices 重算 97.5% 区间 hull、无效 draw 数和 halfwidth；之后逐项与 captured `interval_summary` 核对，再把派生 summary 和**同一 snapshot**传入 C gate。

文字流程：`C calibration manifest + loop matrix + interval summary -> hash/split/action/kernel/axis/ID preflight -> 四个 paired loop means -> L=2/5/10 bootstrap -> 30,000 draws 的 invalid denominator + percentile hull -> summary 数值与哈希一致才交 C gate -> draft/abstain`。合成端到端样例用 12 个常数 loop configuration，读入文件 `3/3/0/0`、配置 `12/12/0/0`、draw `30,000/30,000/0/0`，总 evidence source bytes `8/8/0/0`；捕获后覆写磁盘 NPZ 仍按快照通过，summary 值篡改和 validation/sealed split 均拒绝。Wilson evidence adapter suite **13 passed**，PR #6 全仓 CPU suite **299 passed**。这些常数 toy 只检查同字节传递、符号/轴和 denominator，不是覆盖率或物理数据证据；text-flow 包含 interval 与失败分母，因此本轮不伪造物理诊断图。

边界：reader 的 strict manifest/NPZ/summary schema 是本轮实现的数据接口约定，尚未从真实 measurement producer 的输出核准。确定 bootstrap seed 目前沿用既有 retrospective diagnostic 的 `20261125 + block_length`，当前 lane contract 冻结了 block lengths/draw count/alpha，却未单独冻结 seed；不得把此 seed 说成已审阅的研究决定。虽可重算 interval summary，bootstrap coverage calibration、依赖 gap/TV、输入 HMC provenance、review/authorization 内容仍由外部收据负责；示例的 `DRAFT_PENDING_TASK_VALIDATION` 也绝非统计或物理认证。实际 gauge/loop 输入读取仍为 `0/0/0/0`，未运行 GPU/QUDA。

后续软件工作：先让经审阅的 production measurement exporter 输出并冻结这些 manifest/NPZ schema、source hash 与 seed；另写测试覆盖 exporter↔reader agreement、所有 summary 字段/每个 block-length 的失败率、source map 缺项/错 hash、非有限或非正 ensemble means 和 byte-budget 超限。随后由独立 reviewer 审 C-lane block-bootstrap coverage 与 Creutz 公式；只有授权且独立的 calibration measurement/coverage receipts 到位后才能接入物理 lane。D0–99 retrospective 包永不因新 reader 改标为 calibration，validation/gap/shared holdout/confirmation 仍关闭。

### 2026-11-26 immutable NPZ 解压预算防护

C calibration loop reader、D0–99 retrospective snapshot parser 和 Optimize D06 q-matrix reader 现都在 `numpy.load` 前调用 [`core.npz_safety.validate_npz_payload`](../../core/npz_safety.py)。它验证 NPZ 成员为唯一、扁平的 `.npy` 项，读取受限 NPY header 检查 dtype/shape/声明长度，拒绝 object array，并将 ZIP 解压总量限制在 64 MiB。这个上限与 source snapshot 的压缩字节预算是两道不同检查；压缩小文件不能借高膨胀比迫使 NumPy 分配超预算数组。

文字流程：`captured compressed bytes -> ZIP/NPY 结构预检 -> 解压总量、成员计数与 array-header 长度通过 -> 原 task parser -> split/manifest/axis/inference checks`。shared preflight fixtures 覆盖正常压缩、膨胀拒绝、巨大 shape 欺骗、object dtype 和重复 member；连同 Optimize/C reader 回归定向 **33 passed**，PR #6 全仓 CPU suite **305 passed**。所有正向数据是合成 NPZ；C/F calibration 和实际 loop/spectrum source 分母仍为 `0/0/0/0`。

该防护只约束 NPZ snapshot parser 的预分配资源，不校验 ZIP CRC 之外的授权、data provenance、measurement producer 或物理语义；超过 64 MiB 解压预算的未来 GEVP/thermal 原始数据需设计流式读取并独立复核，不能为适配而取消预算。仍缺 C reader 与受审 production exporter/schema 的一致性、F 的原始 GEVP/thermal parser、coverage/contamination receipts 与研究审阅；`NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 不变。

### 2026-11-26 C lane bootstrap seed 与摘要 schema 冻结

当前 C reader 之前沿用 retrospective diagnostic 的 `SEED_BASE + block_length`，但 calibration 摘要没有声明 seed，故相同 JSON schema 可能代表不同随机数流。现将该计算默认提升到 `wilson-two-lane-selected-v2`：`bootstrap_seed_base=20261125`，每个 `L∈{2,5,10}` 的 NumPy `default_rng(seed_base+L)` 生成圆形 block indices；每个长度 10,000 draws，`alpha_lane=0.025`、central interval level 0.975、无效 draw 最大比例 0.01、halfwidth 目标 0.02。这个 seed 只是沿用已存在的 deterministic default 以固定复现路径，不是按观测结果挑 seed，也不解决 bootstrap coverage calibration。

`wilson-c-creutz-interval-summary-v2` 现要求 summary 同时声明方法、block lengths、draw 数、alpha、invalid-fraction cap、precision target、seed base/rule 和 interval level；reader 从选择合同取得 seed，以该值重算 interval，再与 snapshot 中声明的 resampling protocol 和区间/分母逐项比对。与合同不符的 seed 会在 interval 计算后被拒绝，不进入 C evidence gate。文字流程：`selected protocol v2 -> (L, draws, alpha, caps, seed rule) -> snapshot loop bytes -> deterministic paired bootstrap -> compare v2 summary + denominator -> gate or ABSTAIN`。

新增 synthetic 负控改变摘要 seed，验证其返回 `ABSTAIN_C_SUMMARY_RESAMPLING`；正控断言 reader 输出的 seed、block lengths 与选定合同一致。C lane + lane contract + C development reader 定向 suite **34 passed**；正向测量仍是 12 个常数 loop fixture，source/configuration/draw denominator 为 `3/3/0/0`、`12/12/0/0`、`30,000/30,000/0/0`，不验证 coverage 或有效样本数。实际 C calibration 文件分母仍 `0/0/0/0`，没有 GPU/QUDA、sealed split 或物理测量。

这关闭的是 seed 未声明导致的重现歧义；统计校准、独立 dependence/gap/TV receipt、真实 calibration exporter 对 v2 schema 的符合、独立 reviewer 与授权仍未完成。finite-`T` Creutz 和 ground-state force 仍是分开的 estimand；状态保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 C-development 报告绑定其 NPZ 预检源码

Retrospective C-development parser 现在在输出 `protocol.json` 和 `summary.json` 时记录诊断脚本与 `core/npz_safety.py` 两份 `analysis_source_sha256`，并将两份脚本副本放入新报告目录；`manifest.json` 以报告目录内相对路径覆盖每个文本、CSV、NPZ、PNG 和源码快照。这样即使输出写到项目目录之外，manifest 仍可自包含验证，不再依赖源文件恰好位于输出父目录。

图文数据流：`pinned D0–99 transaction snapshot -> NPZ preflight/parser -> paired Creutz + bootstrap -> README/CSV/PNG + parser source snapshots -> relative artifact manifest`。Wilson snapshot reader、lane-contract 和 source-integrity focused suite **33 passed**；测试按 manifest 验证每个产物哈希，并确认保存的 helper hash 等于 protocol 记录；PR #6 全仓 CPU suite **306 passed**。输入仍是 synthetic regression fixture，D0–99 物理数据并未重读；此改动不改变 retrospective-only 标记，也不建立 calibration coverage、F 谱污染界或生产 reader，lane physical status 仍 abstained/uncertified。

### 2026-11-26 F-lane 污染时间点与 GEVP overlap 上界 reducer

**补上的协议坐标：**旧 F 合同写了 3×3 GEVP 的 fit window `[3,7]`、`tmin={3,4,5}` 与 8 个 `q/h/x` loop corners（两个 kernel、`R=2,3`、`T,T+1`），却没有说明这 8 个角点使用哪个 `T`。这会让生产 parser 各自挑时间，导致边界数值不再对应同一 estimand。现提出 `T=5`、`T+1=6`：两点都在 `[3,7]` 内，也都落入全部三个 `[tmin,7]` 变体的实测窗口；这是协议方法默认值，仍待独立物理/统计 reviewer 审阅，未标成确认性物理输入。

新增 [`spectral_q_bound_reader.py`](spectral_q_bound_reader.py)，只接受 immutable snapshot 中严格格式的**已拟合 support receipt**，不接受路径 fallback。它要求 identity/APE/stout × `R=2,3` × `tmin=3,4,5` × 2/3-state 的 36 个 fit variants；对每个 kernel/R/T 计算正谱上界

```text
q_upper(T) = max_over_(tmin,state_count) sum_n ratio_upper[n] * exp(-gap_lower[n] * T),  T in {5,6}
```

选中的 identity 与 stout 产生 8 个可按力 stencil 顺序消费的 q cells，APE 另列 4 个描述性 basis cells。每个 q cell 的 alpha 按 systematics family `0.0125/28` 分配，再对 6 个 fit variants × 最多 2 个 excited states × ratio/gap 两侧端点预留 24 个 Bonferroni slots；二态模型未用的 slots 不重新分配。reader 检查 schema、units、split、source bytes/hash、variant completeness 和 alpha metadata，并返回最大值对应的 fit variant，**不验证**上游 marginal interval coverage 或正谱假设是否适用于真实 Wilson-loop correlator。

文字流程：`one captured fit-support receipt -> 36/36 GEVP fit variants + alpha/split/hash preflight -> 各 kernel/R/T=5,6 的 ratio_U exp(-gap_L*T) -> 六种时间窗/态数取最大 -> identity/stout 8 q cells + APE 4 descriptive cells -> 仅可送后续同源 force reducer，仍未认证`。合成正控 denominator 为 fit variants `36/36/0/0`、selected q cells `8/8/0/0`、APE cells `4/4/0/0`；缺 fit、重复 variant、状态数组错长、alpha 改写、错 hash 和 gap/validation/sealed split 都 fail closed。q-reader 初版定向 suite **26 passed**；当前 `tests/test_wilson*.py` 为 **89 passed**，PR #6 全仓 CPU suite 为 **316 passed**，`git diff --check` 通过。这些只验证 reducer 与草案结构，synthetic ratios/gaps 不是谱测量、覆盖率校准或污染证据；`physical_score=null`。

接线补充（2026-11-26）：F force-summary wrapper 现从 `q_excited` envelope 的 `gevp_receipt` hash 与同一 `SourceByteSnapshot` 调用 q reader，重算 36 个拟合支持 variants 与 8 个 q 上界；按 stout/identity 和 `(R,T)=(2,5),(2,6),(3,5),(3,6)` 的固定角点顺序，要求 force summary 提供的每个 q corner 不小于对应谱上界，之后才重算 q/h/x 的 force-unit budget 并将同一 snapshots 交给 F bundle gate。文字流程：`q_excited GEVP receipt bytes -> q_upper(T=5,6) -> compare all 8 q corners against force-summary JSON -> q/h/x force propagation -> same-byte F gate or ABSTAIN`。新增正控确认 fit variants `36/36/0/0`、selected q cells `8/8/0/0`、q force corners `8/8/0/0`；q 被低报的负控按 `8/0/8/0`（planned/valid/failed/abstained）逐角点失败并保持 `RunState.abstained`。Wilson evidence adapter + q-reader 定向套件 **23 passed**，完整 Wilson suite **89 passed**，PR #6 全仓 CPU suite **316 passed**。这些都是 synthetic fit-support / force-summary bytes，不给谱假设、上游区间 coverage、h/x 或 force 数据背书。仍未实现/验证：raw correlator-matrix reader、3×3 GEVP 与 overlap/gap interval producer、上游 simultaneous coverage、matched-`N_t=32` thermal `h`、mixed `x`、模型截断四格、force/reference bootstrap 从原始 paired loops 同源重算，以及独立 reviewer/owner authorization。q reader 的输入仍是已经拟合的 support summary；正谱假设和 confidence bounds 不由它验证。F gate 当前能核对 q 不低报并传播调用方提供的 h/x、reference-force 和 model/statistical summaries，但后几项仍需同源 reader/独立 receipts。不得用合成接口打开封存数据或启动 GPU/QUDA；F 继续 `GROUND_STATE_FORCE_UNCERTIFIED`，C finite-`T` Creutz 仍为不同 estimand，双 lane `NOT_READY/UNCERTIFIED`。

### 2026-11-26 F force-summary corner 顺序显式化

复核 q→force 接线时发现 schema v1 只要求 `q/h/x` 是 `2×4` 矩阵，没有在原始 summary 中声明两行对应哪个 kernel、四列对应哪个 `(R,T)`。reader 自身的 q 顺序是 `spatial_stout_rho0.10_n5, identity`，角点为 `R2_T5, R2_T6, R3_T5, R3_T6`；若生产 exporter 交换顺序，数值仍能通过 shape 与预算检查，却可能把 q 上界比较到错误角点。现将 strict input schema 升至 v2，强制携带并逐项比较 `force_kernel_order` 与 `force_corner_order`，仅接受上述两种 canonical order，缺项、反序或其他映射均 fail closed。

文字流程：`same six route snapshots -> strict v2 JSON -> assert kernel rows [stout, identity] and columns [R2_T5, R2_T6, R3_T5, R3_T6] -> compare eight q cells with same-snapshot spectral bounds -> propagate q/h/x -> same-snapshot F gate or ABSTAIN`。positive synthetic fixture 的 summary route denominator 为 `6/6/0/0`、bundle 为 `1/1/0/0`、q force corners 为 `8/8/0/0`；kernel-row 反序和 corner-column 反序两种负控各自得到 summary bundle `1/0/1/0`、八个后续 q corners abstained，RunState 进入 abstained。完整 `tests/test_wilson*.py` **90 passed**；PR #6 全仓 CPU suite **317 passed**。生产输入分母仍 `0/0/0/0`；v2 只固定数组语义，不证明原始 GEVP、thermal `h`、mixed `x`、force/reference bootstrap、coverage、authority 或 reviewer 独立性。schema 迁移仅适用于未来受审 exporter；不得改读封存数据，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、双 lane `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 F-lane moving-GEVP 截断敏感度诊断与 `td` 合同歧义

新增 [`gevp_t0_truncation_diagnostic.py`](gevp_t0_truncation_diagnostic.py) 和[图文报告](gevp_t0_truncation_diagnostic_20261126_v1/README.md)。它以已知四态、三算符正向谱矩阵 `C_ij(t)=Σ_n Z_ni Z*_nj exp(-E_n t)`，按 moving GEVP `C(t)v=λ(t,t0)C(t0)v` 计算 `E_eff=log[λ0(t,t0)/λ0(t+1,t0)]`，比较选定 `t0=1`、固定 `t0=2,3` 和对有限差分两端均满足 `t0≥(t+1)/2` 的敏感度曲线。选定 fit window `t=3…7` 中最大绝对能量偏差分别为 `0.118567`（t0=1）、`0.101543`（t0=2）、`0.064864`（t0=3）、`0.101543`（逐点条件路线）；单位为 `a_t E`。三态恰满秩 fixture 恢复精确基态，加入第四态后的三算符截断产生非零偏差。GEVP 点分母=`19/19/0/0`，物理输入=`0/0/0/0`，认证门=`1/0/0/1`。新测试 **4 passed**；增补后 Wilson 全集 **94 passed**、PR #6 全仓 CPU suite **321 passed**。

这项结果是完全确定的正向、无限时间 extent、无噪声 toy；它不是拟合或覆盖率证据。Blossier 等原始 GEVP 分析给出 moving-GEVP 与 effective-energy 定义，并明确把有限时间 extent 项忽略在近似里，要求时间 extent 足够大；其 `t0≥t/2` 条件用于得到较快的渐近修正阶，并非有限 `N_t` 误差证书。[原文](https://arxiv.org/abs/0902.1265)。本项目 `N_t=16` 的 q 与 matched-`N_t=32` thermal `h` 不能由本 toy 合并推断。

复核当前 [`lane_contract_v2.json`](lane_contract_v2.json) 与 [`spectral_q_bound_reader.py`](spectral_q_bound_reader.py) 还发现：合同写了 `t0=1, td=2`，reader 只核对这两个整数，却没有定义 `td` 是固定 eigenvector diagonalization time、moving GEVP 的某个时间，还是 fit 参数；也未定义 `overlap_ratio_upper` 指原始 smear operator overlaps 还是 GEVP-projected operator overlaps。两者在一般截断谱中不能静默互换。后一节已给出候选固定向量/投影 overlap 定义和 raw-matrix snapshot projection reader；它们仍未写入 lane contract，也未接 q-bound reader。接 gate 前仍须独立审阅该对象定义，并实现上游 cross-correlator producer、状态重叠拟合和区间传播。

文字流程：`4-state exact forward spectrum -> 3x3 C(t) -> fixed-t0 GEVP -> t=3..7 effective-energy pairs -> t0/basis-truncation sensitivity -> identify overlap-object ambiguity -> candidate fixed-vector definition + raw snapshot projection -> keep F uncertified`。raw snapshot reader 的 synthetic schema/投影层现已完成；仍待 `td`/overlap 合同的独立审阅、真实 cross-correlator exporter、covariance-aware GEVP/overlap fit 和 paired interval producer。后续覆盖应含 exact three-state recovery、omitted-state bias、非正/近奇异矩阵、finite-`N_t`、small `Z_0`、bootstrap coverage 与 split/hash；没有经审阅的 producer/consumer 合同、覆盖率、热污染、mixed-sector、force/reference receipts 与授权前，不连接物理 gate，保持 `GROUND_STATE_FORCE_UNCERTIFIED`、`NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 F-lane `td` / overlap 对象提案及精确谱 toy

新增 [`gevp_overlap_object_diagnostic.py`](gevp_overlap_object_diagnostic.py)、5 个定向回归和[图文诊断包](gevp_overlap_object_diagnostic_20261126_v1/README.md)。为使后续 reader 有唯一可执行定义，先给出候选默认值：`t0=1` 是广义本征问题的 metric reference；`td=2` 是固定一次的 principal-vector 求解时间，解 `C(td)v0=λ0 C(t0)v0` 并取最大正本征值向量，以 `v0†C(t0)v0=1` 归一化。按本任务相关函数约定 `C_ij(t)=Σ_n Z_ni Z*_nj exp(-E_n t)`，将此向量定义出的固定投影算符 overlap 设为 `Z_n(v0)=Σ_i v0_i* Z_ni`，并计算

```text
q_v(T) = Σ_{n>0} |Z_n(v0)/Z_0(v0)|² exp[-(E_n-E_0)T],  T∈{5,6}.
```

这是一项**供独立审阅的合同提案**，尚未写入 `lane_contract_v2.json`，也未接入 q-bound reader 或物理 gate。有限四态、三算符、无限时间 extent、无噪声 toy 显示对象差异非常大：`td=2` 投影的 `q(5),q(6)=8.8819,7.7106`；三个原始算符中的最大值为 `0.9880,0.7742`，前者分别约为后者的 `8.99×,9.96×`。保持同一四态谱，只改固定投影时间 `td=3,4,5`，`q(5)` 变为 `4.2709,1.4458,0.4735`；与此同时 `cond[C(td)]` 从 `29.4` 增至 `45.9`。因此当前数据结构中的 `overlap_ratio_upper` 必须明确是某个固定 GEVP-projected operator 的逐态比值，不能接受未说明是原始 smear 基还是投影态的数组。toy 的 `q(T)` 只表示正向谱污染项，不等于有效能量偏差；结果不意味着真实投影必然更差，也不确定生产 `td`。

图文流程：`exact 4-state spectrum + 3 bare operators -> solve (td,t0) principal vector -> C(t0)-normalize and fix phase -> derive projected Z_n -> q(T=5,6) -> compare original-basis objects and td choices -> reviewer candidate only; F remains uncertified`。分母：原始算符×T 单元 `6/6/0/0`，GEVP `td×T` 单元 `16/16/0/0`，物理 correlator/spectrum 输入 `0/0/0/0`，认证门 `1/0/0/1`（planned/valid/failed/abstained）。新增测试验证三态恰满秩时 excited overlaps 消去、第四态截断时 q 对象/td 敏感、向量缩放/相位与可逆 operator-basis 变换不改 q，以及奇异 metric/零基态 overlap 拒绝；新增定向测试 **6 passed**，全复跑结果见本节最新验证快照。

本段固定 GEVP-projected q 是历史候选，现不作为 kernel-indexed q 的合同对象；当前对象选择见本文顶部。独立物理 reviewer 仍需审 `C_ij` 共轭/指标约定、裸 kernel↔basis 映射、正谱适用性，以及 `td=2` 作为拟合辅助/状态标签是否合适；实现侧仍需同一 `SourceByteSnapshot` 的 raw 3×3 matrix → covariance-aware joint state/overlap fit → paired interval reader。覆盖要包括有噪声 bootstrap、有限-`N_t` 双向谱、近简并态、接近零的 `Z_0(k)`、GEVP 投影向量换相位/基变换和估计覆盖率。没有受审合同、同字节 raw correlator、matched-`N_t=32` 热项、mixed `x`、force/reference intervals、独立 coverage/review 与授权之前，不能由 toy 数据填入 `q`，不能连接 F gate；继续 `GROUND_STATE_FORCE_UNCERTIFIED`、`NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 F-lane covariance-aware joint spectrum 与 q 上界覆盖诊断

新增 [`f_lane_joint_spectral_gls_diagnostic.py`](f_lane_joint_spectral_gls_diagnostic.py)；该 pilot 的历史定向测试文件已于 2026-12-06 测试精简时删除，历史测试计数仅作记录；保留[可复核报告](f_lane_joint_spectral_gls_20261126_v1/README.md)。脚本在每份 synthetic panel 内，从 3×3 Hermitian correlator 的 `t=1..7`、共 63 个独立实/虚分量估计同一 full covariance，经候选 25% diagonal shrinkage 与 `1e-10` eigen floor 后白化联合拟合 18 个共享能量/overlap 参数；`t0=1` GEVP 只用于初始化。评估 bare operator 0/2、`T=5,6` 上 `qhat + 1.95996 SE_delta` 的逐点上界。每种 noise/block 数的 200 panels 按预先固定 replicate index 分为 100 calibration + 100 holdout；另用 `(q_true-qhat)/SE_delta` 的有限样本 split-conformal 次序统计量产生独立 synthetic holdout 上界，`ceil((n_cal+1)×0.975)` 超出计划样本或分位为无穷时记为 abstain。报告同时保留覆盖率 Wilson MC 区间、逐 panel/逐 q cell 表、脚本快照、source/artifact hashes 与图。

首选 delta-method 对照在 800/800 panels、3200/3200 q cells 都有效，但 16/16 单元的覆盖点估计仅为 `0.870–0.960`，全部低于 `0.975` 目标；其中 14/16 单元的 Wilson 95% Monte Carlo 上限也低于目标，故本合成设计下不应将未校准 delta rule 作为 q certification 基线。split-conformal 在 16/16 strata 得到有限 calibration multiplier，holdout `1600/1600` 有效，点覆盖为 `0.930–0.990`；仍有 2/16 strata 的 Wilson MC 上限低于 0.975。中位 `q_upper/q_true` 为 `1.017–1.246`，显示覆盖与保守度的代价。有限样本 split-conformal 的边际保证依赖同一 stratum 内 exchangeability；这次固定 synthetic holdout 有 MC 波动，不能把理论保证写成每个有限测试批次均达到名义值。

图文流程：`exact 3-state source -> independent noisy block matrices -> same-block covariance/shrinkage -> GEVP init + joint GLS fit -> pointwise q/delta upper -> calibration IDs 0:100 choose conformal score rank -> disjoint IDs 100:200 estimate holdout coverage and bound conservatism -> physical F gate abstains`。运行分母为 synthetic panels `800/800/0/0`、pointwise q cells `3200/3200/0/0`、conformal finite calibrator strata `16/16/0/0`、holdout q cells `1600/1600/0/0`；实际 Wilson measurement/source bytes `0/0/0/0`，认证门 `1/0/0/1`。定向测试 **9 passed**；报告 9 个 artifact hashes 与 source snapshot 均核对一致。测试只覆盖 CPU/synthetic numerical path，不运行 GPU/QUDA。

负结果及下一步：上述 generator 恰好三态、无限时间 extent、独立 Gaussian block、同源估 covariance，且校准 truth 由 simulator 已知；它没有 omitted fourth state、近简并谱、接近零的裸 ground overlap、finite-`N_t` 热项 `h`、mixed-sector `x`、HMC chain dependence、`q/h/x` familywise 预算或生产力/reference propagation。应先扩为 omitted-state / small-overlap / non-Gaussian 与 block-chain stress，比较 split-conformal、block bootstrap 和 profile bound，并按完整 q/h/x family 报 coverage 与 abstention；不能因这次同生成器的 conformal 点覆盖接近 0.975 就把方法接入物理 gate。raw same-byte matrix parser、真实 calibration truth/授权、独立 contamination receipts 和 reviewer 仍未完成；继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，C finite-`T` Creutz lane保持独立。

### 2026-11-26 raw matrix snapshot → joint GLS fit variants 接线

在既有 [`f_lane_raw_matrix_snapshot_diagnostic.py`](f_lane_raw_matrix_snapshot_diagnostic.py) 的严格 manifest+NPZ parser 上新增 [`f_lane_raw_matrix_joint_fit_diagnostic.py`](f_lane_raw_matrix_joint_fit_diagnostic.py)。该入口把 reader 已校验的 `correlator_matrices` 从同一 `SourceByteSnapshot` 交给 3×3 Hermitian full-covariance joint fitter；没有重新读原路径。按当前 selected q contract 的 `[identity, APE, stout]` 裸 basis 映射，对每个 `R=2,3` 运行 `tmin=3,4,5`、`n_states=2,3`、拟合时间 `tmin..7`。每个共享矩阵谱 fit 同时估计三个 bare basis 的 `q(T=5,6)`，因此报告有 12 个 joint fits、36 个 kernel/R/window/state fit variants、72 个 q candidate cells。两态 GEVP 初值在 `C(t0)` 的两个主正特征子空间内求解；遇到 block 数不大于 `9×N_t` 时先按完整 raw covariance 样本门记 abstain。

80-block synthetic snapshot 正控的分母为 source bytes `2/2/0/0`、joint fits `12/12/0/0`、kernel variants `36/36/0/0`、q candidates `72/72/0/0`；8-block 负控对应 `12/0/0/12`、`36/0/0/36`、`72/0/0/72`。snapshot 捕获后改写两个输入路径，wrapper 仍以捕获 bytes 完成相同 fit 并匹配原哈希。诊断包包含按 kernel/R/T 分面的 q 图、每个 fit/variant/q cell 的 CSV、method/contract/source snapshots 与 artifact hashes；raw-matrix joint-fit 定向测试 **3 passed**，joint-GLS coverage tests **9 passed**，Wilson 全集 **154 passed**，PR #6 全仓 CPU suite **389 passed**。数据流：`captured manifest+matrix NPZ -> strict raw reader -> same-snapshot 3×3 matrices -> 12 full-covariance 2/3-state fits -> 36 kernel variants -> 72 q estimates/uncalibrated delta errors -> gate abstains`。

此接线只产出探索用 `qhat` 与 delta standard error，没有 `ratio_upper/gap_lower` support、endpoint alpha slots、六 variants 的 familywise envelope，也未接到 `spectral_q_bound_reader` 或 F gate。紧邻的 800-panel coverage study 已在同一 exact-three-state 条件下发现 delta upper 明显 undercoverage；故本报告中的 `q_upper` 明确标为未校准且不得用作物理输入。拟合仍以 exact-three-state synthetic Gaussian snapshot 生成，未验证 omitted-state、finite-`N_t`、真实非高斯/链依赖、热态 `h`、mixed `x` 或 positive reference force；生产 cross-correlator exporter、授权 calibration bytes、上游 interval coverage、independent review 与污染 receipts 仍缺。继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，C finite-`T` Creutz lane保持独立。

### 2026-11-26 joint GLS 区间的失配与块相关压力诊断

按上一节明确的 CPU-only 下一步，新增 [`f_lane_joint_spectral_stress_diagnostic.py`](f_lane_joint_spectral_stress_diagnostic.py)、该诊断当时的 `test_wilson_f_lane_joint_spectral_stress_diagnostic.py`（2026-12-04 已按测试精简记录删除）和[图文审阅包](f_lane_joint_spectral_stress_20261126_v1/README.md)。固定六种正向谱场景：matched 三态独立高斯块、四态真值由三态模型拟合、首激发能隙 `E1-E0=0.025`、裸算符 2 的基态 overlap `|Z0|=0.04`、每 panel 内 stationary AR(1) 块相关 `rho=0.75`、以及协方差匹配的独立 Student-t5 块创新。每种 80 个独立 panel，每 panel 96 blocks、相对噪声 4%、拟合时间 `t=1…7`；每种场景前 40 panels 作 split-conformal 校准、后 40 作留出。AR(1) 的近似有效 block 数为 `96*(1-rho)/(1+rho)≈13.7`，而被测 GLS 仍使用 IID 样本协方差除以 96，正好暴露独立块假设失效时的风险。所有 q 都在 bare operators 0/2、`T=5,6` 逐点评估；不控制 q/h/x 联合家族错误率。

六类生成器共 `480/480/0/0`（planned/valid/failed/abstained）拟合 panel、`1920/1920/0/0` q cells；其中 `960/960/0/0` 留出 q cells 有效，24/24 conformal strata 有有限校准量。delta upper 的留出覆盖率分别为 matched `0.950`、第四态遗漏 `0.875`、近简并 `0.875–0.900`、小 overlap `0.775–0.875`、AR(1) `0.500–0.750`、Student-t5 `0.975`；除 matched 与 Student-t5 外，其余场景各 4 个 q cell 的 Wilson 95% Monte Carlo 上限均低于 0.975。split-conformal 的点覆盖分别为 `1.000`、`0.975–1.000`、`1.000`、`0.925–0.975`、`0.975`、`1.000`；小 overlap 场景仍有 2/4 cell 的 Monte Carlo 上限低于目标，不能由有限样本点估计宣称逐 cell 覆盖达标。各场景 conformal median `q_upper/q_true` 范围依次为 `1.120–1.233`、`1.078–1.210`、`2.195–2.456`、`1.366–1.700`、`1.227–1.456`、`1.068–1.153`；近简并上的覆盖改善伴随约 2.2–2.5 倍保守上界。独立 Student-t5 下 delta 与 conformal 都覆盖较好，但只说明这次有限样本和自由度 5 的协方差匹配生成器。图中蓝点为 delta、橙色空心点为 split-conformal，误差条为各 40 个留出 panel 的 Wilson 95% 区间。

文字流程：`六种 truth/noise/dependence scenario -> 每 panel 96 correlated/noisy 3x3 matrices -> 固定三态 full-covariance GLS fit -> 前40 panel 校准 (q_true-qhat)/SE -> 后40 panel 分别计算 delta/conformal pointwise upper -> 覆盖率/区间宽度/Wilson MC 图与完整分母 -> certification abstains`。`tests/test_wilson_f_lane_joint_spectral_stress_diagnostic.py` **6 passed**；PR #6 完整 CPU suite **395 passed**，Wilson 定向 suite **160 passed**（本轮 Wilson 专项计数为旧 154 项 + 新增 6 项）；本报告 9 个产物 SHA-256 全匹配，`git diff --check` 通过。物理测量分母 `0/0/0/0`，认证门 `1/0/0/1`。

解释与边界：在选定 synthetic scenario 内，split-conformal 的 panel-level exchangeability 在这些有限 holdout 中通常比 delta 规则稳健；它使用模拟 truth 校准，不能直接移植到物理样本。独立 panel 内的 AR(1) 序列不破坏跨 panel exchangeability，但它让 IID delta SE 严重低估不确定度；同样也说明真实分析必须估计链相关时间或采用有证据支持的依赖区间。Student-t5 结果没有重现严重欠覆盖，说明本次偏差主要由模型失配、弱 overlap 与块相关驱动，不能笼统归因于“非高斯”。近简并谱令 joint fit 条件数中位数升至约 `850`（对照 matched 约 `364`），且 conformal 上界明显增宽。当前实验尚未比较 moving-block bootstrap/profile-likelihood，也未纳入 finite-`N_t` 热项 `h`、mixed `x`、生产正谱适用性和全 familywise q/h/x envelope；不得将点态 synthetic conformal 上界送入 q reader/F gate。保持双 estimand 分离：C 使用有限-$T$ Creutz，F 使用基态静态力；两者均 `NOT_READY/UNCERTIFIED`，F 为 `GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。下一个 CPU 诊断应在同六个预设 scenario 上加 moving-block bootstrap/profile-likelihood，逐 panel 记录失败和 abstention；生产推进仍须等独立 reviewer、获准 calibration snapshot 与污染 receipts。

### 2026-11-26 joint GLS 区间的 circular moving-block bootstrap 对照

按上节的 CPU-only handoff，新增 [`f_lane_joint_spectral_mbb_diagnostic.py`](f_lane_joint_spectral_mbb_diagnostic.py)；该 pilot 的历史定向测试文件已于 2026-12-06 测试精简时删除，历史计数仅作记录；保留[图文报告](f_lane_joint_spectral_mbb_20261126_v1/README.md)。输入是经 artifact/source SHA-256 核验的六场景 synthetic GLS stress bundle。每场景固定使用独立前 40 panels 校准 split-conformal、后 40 panels 测试；在每个留出 panel 的 96 个顺序 block 上以 circular moving-block 重抽、固定 block length `L=8`、每 panel `B=40` 次，并对每次重抽完整重拟合三态 full-covariance GLS。`L=8` 依据 AR(1) `rho=0.75` 的约 7-block integrated correlation scale 预先固定，所有情景共用；没有用测试结果调参。MBB 单侧 97.5% 使用 `ceil((B+1)*0.975)` 次序统计量，因此 `B=40` 时取样本最大值；任何失败/缺失的 q bootstrap 值按 `+infinity` 处理，抽样数不足或所选次序统计量无穷即 abstain。此 `B` 的尾部解析度很粗，结果是方法 pilot。

总分母为 holdout panel `240/240/0/0`、bootstrap refit `9600/9510/90/0`、q bootstrap estimates `38400/38040/360/0`、MBB q intervals `960/860/0/100`（均为 planned/valid/failed/abstained）；90 次失败拟合来自 small-`Z0` `77` 次与 AR(1) `13` 次。small-`Z0` 有 `68/160` 个 q interval abstain（每个 cell 17/40），AR(1) 有 `32/160` abstain（每个 cell 8/40）；其它四个场景各 `160/160` 有效。条件于有效区间的 MBB 覆盖范围分别为 matched `0.975–1.000`、omitted-4th `0.975–1.000`、near-degenerate `0.925`、small-`Z0` `0.957`（仅 `23/40` 有效）、AR(1) `0.875–0.969`（`32/40` 有效）、Student-t5 `0.950–1.000`。同一留出样本的 conformal 范围分别为 `1.000`、`0.975–1.000`、`1.000`、`0.925–0.975`、`0.975`、`1.000`；Wilson 95% Monte Carlo 区间和中位上界/真值比均逐 cell 保存在 `method_comparison.csv`。

![六情景的逐点上界覆盖比较](f_lane_joint_spectral_mbb_20261126_v1/method_coverage.png)

结论仅限这些模拟：moving-block 处理 AR(1) 的点估计比 IID delta 明显改善，但 operator 0 的覆盖为 `0.875` 且有 20% cell abstention，未达到目标；近简并场景 MBB 为 `0.925`，明显低于同样本 conformal 的 `1.000`，所以不应把 MBB 提升为 F-lane 认证候选。small-`Z0` 的 `0.957` 覆盖只基于约 58% 可报告区间，不能忽略其高失败/弃权率。Split-conformal 在这些合成 panel 上总体较好，但仍依赖 calibration/holdout panel exchangeability 和模拟真值，不能转作真实链保证。该 MBB 是基于拟合 qhat 的重抽分位数，不校正三态模型结构性偏差，也不包含 thermal `h`、mixed `x`、正谱适用性、q/h/x familywise 多重性或 production contamination。

图文流程：`验证六场景来源 hashes -> 固定 40 校准 / 40 留出 -> 对留出每 panel 做 L=8 circular block resampling × 40 -> 失败值记 +infinity -> 重拟合 3-state GLS 并形成逐点 q upper -> delta/conformal/MBB 同样本比较 coverage、MC 区间、宽度与 abstention -> 物理认证 abstain`。新增测试 **6 passed**，覆盖 circular chunk adjacency/seed 确定性、有限样本秩、失败弃权、输入 source hash、报告图文、分母和 no-clobber；Optimize+Wilson 定向集合 `318 passed`（Optimize `152`、Wilson `166`），PR #6 全仓 CPU suite `401 passed`。报告目录 **11/11** artifact hashes 一致，代码 source hashes 匹配；本轮未读取 Wilson measurement/封存 split/GPU，物理分母 `0/0/0/0`，认证 `1/0/0/1`，状态保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。剩余 CPU 项改为较高 `B` 的尾部稳定性、小范围事先固定的 `L` 敏感度，以及 profile-likelihood 对照；若这些方法仍在 near-gap / small-overlap / AR(1) cell 欠覆盖或高弃权，就全部维持 diagnostic-only。之后真实推进仍需同字节 production correlator、有限-$N_t$ `h`、mixed `x`、reference-force 与独立 review/授权。

### 2026-11-26 joint GLS 区间的 B=80 moving-block bootstrap 尾部稳定性复核

依照上一节“只补尾部抽样数，不重调 L”的方案，新增 [`f_lane_joint_spectral_mbb_b80_diagnostic.py`](f_lane_joint_spectral_mbb_b80_diagnostic.py) 与[图文报告](f_lane_joint_spectral_mbb_b80_20261126_v1/README.md)。脚本先逐项验证 B=40 报告的 artifact/source hashes，原样复用 bootstrap indices `0:40`，再按原 seed 公式只补 indices `40:80`；六个 scenario、40 个独立 holdout panel/场景、`L=8` 和 q 家族定义均不变。B=80 的 97.5% 次序统计量 rank=`79`，有失败值仍按 `+infinity` 保留，所以一次失败不必然导致弃权，两个或更多失败可能将 rank 推到无穷值。该方案只改善尾部分辨率，不提供新的有限样本 coverage 定理。

全量分母：新增重拟合 `9600/9520/80/0`、新增 q estimates `38400/38080/320/0`；合并原 B=40 与新增抽样后，B=80 refits=`19200/19030/170/0`、q estimates=`76800/76120/680/0`；B=80 q intervals=`960/876/0/84`（planned/valid/failed/abstained）。相较 B=40 的 100 个区间弃权，B=80 降至 84；small-`Z0` 仍每 q cell `25/40` 可报告、`15/40` 弃权，AR(1) 每 cell `34/40` 可报告、`6/40` 弃权。

条件于有效区间的 B=80 覆盖率范围：matched `1.000`、omitted-4th `0.975–1.000`、near-degenerate `0.925`、small-`Z0` `0.960–1.000`、AR(1) `0.912–1.000`、Student-t5 `0.950–1.000`。其中 near-gap 与 B=40 一样保持 `0.925`，说明加大 B 没有解决这一失覆盖；AR(1) 比 B=40 的 `0.875–0.969` 有改善，但部分 cell 仍达不到 0.975 且存在弃权。small-`Z0` 仅约 `62.5%` intervals 可报告，故其较高的条件覆盖不能单独作为可用性证据。图中的每格仍只有 40 个 outer holdout panels，Wilson Monte Carlo 区间宽；逐格 coverage、MC 区间、区间宽度和 P/V/F/A 分母在 `method_comparison.csv`。

![B=40 与 B=80 点态覆盖比较](f_lane_joint_spectral_mbb_b80_20261126_v1/method_coverage.png)

解释：增加 bootstrap 次数只让经验尾分位更细，不能修复三态拟合遗漏态的偏差、近简并谱的识别困难或真实链依赖未知。MBB 仍不如同场景 split-conformal 稳健，且 conformal 也只对声明的跨 panel exchangeability 条件成立；两者均不得送入 q reader/F gate。报告 hashes **12/12** 一致，来源文件与协议 hashes 匹配；B=80 smoke **5 passed**；Optimize+Wilson 定向集合 **323 passed**（Optimize 152、Wilson 171），PR #6 全仓 CPU suite **406 passed**。文字流程：`验证 B40 report -> 复用相同留出 panel 的40个既有 draws -> 固定 seed 补40个 draws -> rank79 合成 B80 upper -> 对比覆盖、宽度、弃权 -> 认证仍 abstain`。物理 measurement 分母 `0/0/0/0`、认证 `1/0/0/1`，继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

后续 CPU 工作缩小为 profile-likelihood 上界对照，以及只有在先验固定区间方案下才做的 L 敏感度；若 profile 也不能在 near-gap / small-overlap / AR(1) 场景同时达到覆盖并控制弃权，应停止继续调纯 bootstrap 参数，保留 abstain 并等待真实 calibration/source receipts、污染项和独立 review。

### 2026-11-26 F-lane profile-likelihood 对照完成：失败率使其保持 diagnostic-only

已完成 [`f_lane_joint_spectral_profile_diagnostic.py`](f_lane_joint_spectral_profile_diagnostic.py) 的完整合成 CPU pilot，并生成[图文报告](f_lane_joint_spectral_profile_20261126_v1/README.md)、[逐区间与逐格 CSV](f_lane_joint_spectral_profile_20261126_v1/profile_intervals.csv)及[覆盖图](f_lane_joint_spectral_profile_20261126_v1/method_coverage.png)。区间定义为固定每 panel regularized covariance 的三态 joint-GLS profile：最大化 $q$，约束 `chi2(q)-chi2_min <= 3.841458820694`。该 cutoff 在 regular Wilks 假设下对应双侧95% LR set 的上端点；这里既没有有限样本保证，也没有 profile 对协方差估计误差的传播。拟合用解析 model/profile-transform/constraint Jacobian 的 SLSQP；报告 source snapshot、输入报告和各 artifact hashes 均可核对。图中 `x` 表示该 cell 无有效区间，画在 $y=0.5$ 仅为视觉占位，**不是 50% 覆盖率**。

全量 planned/valid/failed/abstained 分母为 `960/432/528/0`；holdout panel 为 `240/240/0/0`，物理测量 `0/0/0/0`，认证门 `1/0/0/1`。528 个失败中，452 次达到 1000 iteration 上限、54 次报告 positive directional derivative、20 次约束不兼容、2 次 LSQ 子问题奇异；失败记录的 iteration 中位数/最大值为 `704/1000`，其中102次同时触及参数边界。由于失败状态优先级高于边界弃权，此次单独计为 abstained 的是0；边界触碰已保留在逐行收据。

逐情景诊断（profile coverage 均条件于有效区间；每个 operator/time cell 计划40个）：

| 情景 | valid/failed/abstained | op0 T5 / T6 覆盖率（有效数） | op2 T5 / T6 覆盖率（有效数） |
|---|---:|---:|---:|
| matched 三态 IID | 82/78/0 | 0.969 (32), 0.974 (38) | 1.000 (5), 0.857 (7) |
| 遗漏第四态 | 88/72/0 | 0.861 (36), 0.868 (38) | 0.875 (8), 0.667 (6) |
| 近简并能隙 | 37/123/0 | 0.875 (16), 0.800 (15) | 0.800 (5), 1.000 (1) |
| 小 ground overlap | 35/125/0 | 0.800 (15), 0.850 (20) | 无有效区间 (0), 无有效区间 (0) |
| AR(1), rho=0.75 | 106/54/0 | 0.459 (37), 0.525 (40) | 0.846 (13), 0.625 (16) |
| Student-t5 IID | 84/76/0 | 0.971 (34), 0.974 (39) | 1.000 (5), 1.000 (6) |

文字结论：遗漏态与 AR(1) 下显著欠覆盖；近简并和小 overlap 有大量失败，成功区间的条件覆盖不能代表全部计划样本。与同一 panel 上的 B=80 MBB / split-conformal 对照相比，本 profile 方法在遗漏态、近简并及 AR(1) 都没有显示可接受的 coverage-and-yield 组合；`method_comparison.csv` 给出每格 MC interval 和有效分母。故停止把 profile-likelihood 作为 q 上界候选，不将其送进 `spectral_q_bound_reader.py` 或 F gate，也不通过只筛成功 optimizer 结果声称覆盖已校准。F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

图文流程：`校验 B80 与 stress 输入 hashes -> 固定六类合成 panel 与 per-panel covariance -> 三态 joint GLS -> 解析重参数化固定 q 做约束 profile -> 记录 960 项 P/V/F/A、边界与失败原因 -> 仅对有效项报告点态 coverage/MC interval -> F 认证 abstain`。本节 7 项定向测试通过；本轮全仓 CPU suite **413 passed**，Wilson 定向 suite **178 passed**，Optimize+Wilson 定向 suite **330 passed**。README 与覆盖图可由冻结的 CSV 用 `--refresh-derived` 重建，不重新拟合；协议会记录这项 derived-only 刷新。图、数字与输入范围均为 synthetic CPU evidence，不支持 production Wilson 的误差或污染界。

剩余工作不是再扩大 B 或隐去失败：若仍要保留 profile 研究，只能先用独立实现审阅及已知参数解析 toy 检查数值算法，再预先冻结 multi-start 或一维 q-profile 路线并按全分母校准；若 yield/coverage 仍差则删除候选。完成物理 F lane 仍需要 owner/reviewer 审阅后的 raw cross-correlator snapshot、overlap/gap 与有限-$N_t$ 热污染 `h`、mixed-sector `x`、同源 paired force/reference 误差预算以及其独立数据/授权收据；在用户指定的数据封存状态下不读取任何 sealed split，也不启动 GPU/QUDA。

### 2026-11-26 block-length sensitivity 预注册（执行前冻结；已完成）

为补完 B40/B80 handoff 中“只有先验固定方案才做 `L` 敏感度”的剩余 CPU 项，先固定比较族 `L={6,8,10}`：`L=8` 使用既有 B40/B80 报告，新增只跑 `L=6` 与 `L=10`；三个值在 baseline 结果之后做的是**同一组六情景 synthetic holdout 上的描述性方法敏感度**，不构成独立确认或新的覆盖率校准。`L=6/10` 分别位于既定 `L=8` 两侧各2个配置块，不按此次扫描结果再改候选值。

冻结的共同设置：六个既有场景、前40 calibration / 后40 holdout panels、每 cell 40 个 circular moving-block refits、相同 panel/bootstrap-index seed 流、97.5% 上界次序统计量 `rank=40`；失败 q draw 继续视为 `+infinity`，不能从分母删掉。逐格并列 P/V/F/A、coverage 与 Wilson MC interval、有效区间比例和 median upper/true；按 op0/op2、T=5/6 画四面板覆盖图。报告须显式注明三个 L 共用相同 holdout，且 `L=8` 的原 B40 结果已被看过；不据此挑出“最佳 L”、不调整下一个确认方案，也不送入 q reader/F gate。

停止规则：完成这两个预固定 scan 后，不再继续用同一 generator/holdout 调 block length 或 B；无论某个 L 的有限样本点覆盖如何，全部仍为 diagnostic-only。只有获得新的独立 calibration panels、明确的 dependence/coverage 目标与独立 review 后，才讨论新的候选。真实 F lane 的谱、热项 `h`、mixed 项 `x`、force/reference budget 与授权边界保持上一段状态。

### 2026-11-26 block-length sensitivity 扫描完成：L=6/8/10 均保持 diagnostic-only

按上方冻结方案完成[总览报告、逐格表和覆盖图](f_lane_joint_spectral_mbb_length_sensitivity_20261126_v1/README.md)，代码为[`f_lane_joint_spectral_mbb_length_sensitivity.py`](f_lane_joint_spectral_mbb_length_sensitivity.py)；该块长扫描已停止，保留图文报告作为历史结果。`L=8` 复用先前已看过的 B=40 结果；仅新跑 `L=6,10`。同一 240 个 deterministic holdout panels、40 个 calibration panels/scenario、40 个 holdout panels/scenario、每 panel `B=40`、上界 rank 40 不变。三个长度共用 `9,600/9,600` 个 `(scenario, panel, bootstrap-index)` seed keys；每个 L 的圆形 chunk layout 按其 block length 改变。该 seed coupling 与相同面板配对使结果适合描述配置敏感度，但不是独立重复。

![L=6/8/10 的逐点覆盖与 Wilson Monte Carlo 区间](f_lane_joint_spectral_mbb_length_sensitivity_20261126_v1/coverage_by_L.png)

| L | q interval planned/valid/failed/abstained | bootstrap refit planned/valid/failed |
|---:|---:|---:|
| 6 | 960/860/0/100 | 9,600/9,522/78 |
| 8 | 960/860/0/100 | 9,600/9,510/90 |
| 10 | 960/852/0/108 | 9,600/9,512/88 |
| 三长度重复分析项合计 | 2,880/2,572/0/308 | 不是独立的 2,880 个样本 |

三长度都复用同一 240 holdout panels；因此合计 interval 行是重复分析条目，不得当作 720 个独立 panel。分情景、四个 operator/time q cell 的 coverage 均为**条件于有效区间**，完整逐格 `n/40`、95% Wilson MC intervals、median upper/truth 和相对 L=8 的差值在 `length_sensitivity.csv`：

| 情景 | L=6 valid / coverage 范围 | L=8 valid / coverage 范围 | L=10 valid / coverage 范围 |
|---|---:|---:|---:|
| matched 三态 IID | 160/160；0.975–1.000 | 160/160；0.975–1.000 | 160/160；0.975–1.000 |
| 遗漏第四态 | 160/160；0.950 | 160/160；0.975–1.000 | 160/160；0.925–0.950 |
| 近简并能隙 | 152/160；0.921–0.947 | 160/160；0.925 | 160/160；0.925 |
| 小 ground overlap | 96/160；0.917 | 92/160；0.957 | 92/160；0.913–0.957 |
| AR(1), rho=0.75 | 132/160；0.909 | 128/160；0.875–0.969 | 120/160；0.967–1.000 |
| Student-t5 IID | 160/160；0.950–1.000 | 160/160；0.950–1.000 | 160/160；0.975 |

解读：此扫描没有给出一个跨压力情景全面占优的 L。`L=10` 的 AR(1) 条件覆盖较高，但该场景 160 个 q interval 中仅 120 个有效；`L=8` 在遗漏第四态场景较高；小 overlap 的 yield 在三个 L 都偏低；近简并覆盖约 0.92–0.95。每格仅 40 个 holdout panel，MC 区间较宽，且扫描重复使用同一 synthetic holdout。图中 `x` 若出现代表零有效区间，y=0.5 仅作绘图占位；此图这次的所有 MBB cell 均有至少一个有效区间。故不从已观察 holdout 选 L、不继续调 B/L，也不把结果送入 q reader/F gate。

首次生成总图时，Wilson 上端点 `0.9999999999999999` 与覆盖点 `1.0` 出现 1 ulp 的浮点次序差，导致 matplotlib 拒绝负误差条。所有 L=6/10 拟合与 bootstrap CSV 已完成并留存；随后仅对通过 SHA-256 的冻结子报告重建总表和图，绘图端点只在 `1e-12` roundoff 内扩展以包含点估计，实质不相容仍会报错；没有重拟合或改变规则。报告明确记录这是 derived-only recovery。

本轮 `py_compile` 通过；本文件 6 项定向测试通过；PR #6 全仓 CPU suite **419 passed**；`git diff --check` 通过。顶层产物 hash **6/6**、L=6 和 L=10 各 **12/12** 匹配，9,600/9,600 seed keys 一致。以上仅为 synthetic CPU 方法敏感度：物理 Wilson measurement `0/0/0/0`、认证门 `1/0/0/1`，维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。下一步不再增加同一 generator/holdout 的 L/B 扫描；只在取得独立 calibration panels、授权 raw cross-correlator/spectrum/thermal/mixed/reference receipts 和独立 reviewer 后，推进物理 C/F lane。

### 2026-11-27 F-lane transfer-trace 报告的源码身份封存

复核已有[q/h/x 代数诊断](f_lane_transfer_trace_reader_cpu_20261126_v1/README.md)时发现，图文报告列出了分母与公式，但没有记录形成结果的 reader、lane contract、snapshot integrity 实现和测试文件版本。现为报告保留这四项源码副本，`source_hashes.json` 绑定原路径与 SHA-256，`artifact_hashes.json` 校验 README、source manifest 和四份快照。文字流程：`reader + selected lane contract + SourceByteSnapshot helper + deterministic regression -> 4/4/0/0 source identity -> same-snapshot q/h/x algebra fixtures -> 6/6/0/0 report artifact hashes -> diagnostic only`。真实测量 `0/0/0/0`、F certification `1/0/0/1` 未变。

新增的 report-integrity 测试逐一确认仓库源码与保存快照逐字节一致，并重算所有 artifact digests；`tests/test_wilson_f_lane_transfer_trace_reader.py` **11 passed**。本轮 Wilson 专项 **195 passed**，Optimize+Wilson **354 passed**，PR #6 全仓 CPU suite **437 passed**，`git diff --check` 通过。这只锁定代码与报告身份，不验证调用方 spectrum/overlap summary 的物理来源，也不增加 coverage、thermal `h`、mixed `x` 或 force 误差证据。

后续的非封存软件边界仍是让经独立审阅的 two-sector fit 从同一 raw `C_ij(R,t)` snapshot 生成 `eps_m`、`V_n(R)`、`A_i,mn(R)` 和全分母，再接入 q/h/x reader；在 insertion-time/source-sink/boundary-trace 约定未审阅前不写新物理公式。缺 production bytes、污染/误差预算或授权时保持有限-$T$ Creutz 与基态静态力双 lane 分离、`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读 sealed split、不启动 GPU/QUDA。

### 2026-11-27 proposed two-sector raw-matrix fit 的 synthetic CPU pilot

为继续上一节的软件工作，新增[`f_lane_two_sector_fit_candidate.py`](f_lane_two_sector_fit_candidate.py)：从 immutable `SourceByteSnapshot` 读取 `N_t={16,32}`、`R={2,3}`、`T=3..7` 的 synthetic Hermitian `3x3 C_ij` block 数据；严格核对 manifest、lane-contract/hash、axis order、split 和全部矩阵 Hermiticity，然后以 `N_t=32` 的 forward 2-state fit 初始化一个 2-vacuum × 2-static proposed trace fit。按合同草案固定 `eps_0=0`、两 sector 有序能量和每个 transition-overlap vector 的相位约定；45 个自由参数共同拟合 180 个实矩阵分量，三组固定 `(eps_1 start, excited-overlap scale)={(0.15,0.20),(0.30,0.35),(0.55,0.50)}`，同一份 snapshot 产出 `eps_m,V_n(R),A_i,mn(R)` 与 `q/h/x` 点值。目标函数仅使用各分量 block-SE 的对角权重；不估 full covariance 或 confidence interval。

[图文报告包](f_lane_two_sector_fit_cpu_20261127_v1/README.md)使用 96 个合成 block、相对噪声 `0.003`。三个开始点均收敛到 `chi2_diagonal=111.634` 左右；拟合 Jacobian rank `45/45`，但条件数约 `1.24e5`，说明完整秩不等于参数稳定。`eps_1` toy 偏差为 `0.0250`；`V_0,V_1` 最大偏差约 `0.00475`。24 个 q/h/x cell 均输出，逐分量 `q/h/x` 的最大绝对 toy 偏差约 `9.35e-4 / 1.26e-3 / 1.16e-3`，中位数约 `4.39e-4 / 1.74e-5 / 1.05e-6`；这些是已知双态 generator 下拟合点值误差，不能解释成统计覆盖或物理污染 bound。图左对照 injected 与 fitted spectrum，图右比较 24 cells 的 q/h/x 拟合值和 generator truth。

![两-sector谱与 q/h/x synthetic recovery](f_lane_two_sector_fit_cpu_20261127_v1/two_sector_fit.png)

文字流程：`synthetic raw matrix NPZ + manifest + lane contract -> immutable snapshot -> axis/hash/Hermitian preflight -> Nt=32 forward fit initializer -> 三个 two-sector fit starts -> 45参数联合拟合 -> 24个 q/h/x cell -> diagnostic only`。专项测试 **3 passed**，涵盖 full-rank fit、same-snapshot immutability、closed split、错轴、non-Hermitian 和 stale bytes；PR #6 本轮全仓 CPU suite **442 passed**，`git diff --check` 通过。报告 artifact hashes `19/19`、源码快照 `9/9` 匹配。这个 pilot 只验证了已提议公式在一个匹配 generator 中的 CPU 可实现性：endpoint/source-sink/time-origin 与生产 exporter 的对应仍未经独立审阅；对角权重忽略跨分量 covariance，chi-square 未校准，未测遗漏态、近简并/弱 overlap 的 interval coverage，也未生成 q/h/x simultaneous upper receipts。故不得把拟合摘要送入 F gate；有限-$T$ Creutz C lane仍与此分开，生产 `ground_state_discrete_static_force` 继续 `GROUND_STATE_FORCE_UNCERTIFIED`，总体 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读 sealed split、不启动 GPU/QUDA。

### 2026-11-27 Wilson C/F 估计量与实现公式自审

对照 `lane_contract_v2.json`、`finite_nt_toy.py`、`f_lane_two_sector_fit_candidate.py` 与 `force_budget.py` 做源码级代数核对。C 主点是有限时间的
`chi(R=2,T=5)=-log W(3,6)-log W(2,5)+log W(3,5)+log W(2,6)`，代码先对配对样本 loop means 做正值检查，再按该符号组合 log；它不是 ground-state force。F 主点仍单独为
`[V_stout(3)-V_stout(2)]-[V_identity(3)-V_identity(2)]`，单位 `a_s*a_t*F`。two-sector candidate 按合同使用 `Z0(N_t)^-1 sum exp[-eps_m(N_t-T)] exp[-V_n(R)T] A_i,mn A*_j,mn`；`q/h/x` 分别取 `(m=0,n>0)/(m>0,n=0)/(m>0,n>0)`，其 `delta_log=log(1+q+h+x)`。force helper 对两种 kernel、R=2/3、T/T+1 共 8 个角的 `log1p` 上界求和，使用 `log(1+q+h+x)<=log1p(q)+log1p(h)+log1p(x)`，故是保守三角界，不依赖跨 kernel 或跨角误差独立。

文字流程：`四个同配置 C loop means -> finite-T Creutz log stencil`；独立 F 流程为 `同一 R=2,3 的 3x3 C_ij(N_t,T) -> proposed two-sector spectrum/overlaps -> q/h/x -> 8 force corners -> positive reference-force lower bound + statistical/systematic budgets -> F gate`。公式与当前 contract/helper 一致，但这是本仓源码自审，不是独立 physics review。检索当前 checkout 的 tasks/tests/doc 只找到诊断消费者，没有找到实际生产 Wilson-loop exporter；因此无法从 producer 核实端点、插入时间、方向、边界 trace/归一化或矩阵 source/sink 指标。两-sector candidate 仍以每分量 diagonal SE 加权，45 参数/180 实分量；其 synthetic exact-generator pilot 没有遗漏态、近简并、weak-ground-overlap、协方差覆盖或 simultaneous q/h/x upper bounds。

本项没有新跑测试或新增数据，关闭的是 C/F 估计量、符号和误差传播公式之间的静态一致性检查。不得把公式一致性写成污染小、coverage 通过或生产输出正确。C 仍需获准 calibration loop bytes、coverage/dependence receipt 与 reviewer；F 仍需真实 `3x3` raw matrix、matched `N_t=32` thermal/mixed inputs、经审阅的 exporter convention、joint-fit simultaneous coverage、reference-force/statistical receipts 和独立审阅。两条 lane 保持分开；缺输入时 C/F 均 `ABSTAIN/NOT_READY`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed split closed，不启动 GPU/QUDA。

### 2026-11-27 F two-sector NPZ 解压预算接线

复核 `f_lane_two_sector_fit_candidate.py` 时发现，它对 raw matrix snapshot 校验 byte hash 后直接调用 `numpy.load`，没有在解压前调用共享的 `core.npz_safety.validate_npz_payload`。现在 reader 会先执行默认 64 MiB 的 NPY 成员总展开预算、header、object dtype 和重复成员预检，再进入 `numpy.load`；预检失败保留为明确错误并在数组分配前停止。未来该 fit diagnostic 的源码快照清单也已加入 `core/npz_safety.py`。

文字流程：`captured compressed NPZ bytes -> exact hash/manifest check -> ZIP/NPY uncompressed-size + header preflight -> numpy.load -> matrix schema/Hermiticity checks -> fit`。新增回归用例将预算收紧到 1 KiB，并把 `numpy.load` 替换为“若调用即失败”的 sentinel；预检以 `uncompressed size limit` 拒绝后，sentinel 未触发。`tests/test_wilson_f_lane_two_sector_fit_candidate.py` **4 passed**。共享 NPZ 预检另验证不支持压缩、加密成员和损坏 DEFLATE 都规范化成 reader 可处理的 `ValueError`；source snapshot 超预算只多读 1 字节后停止；`tests/test_source_integrity.py` **17 passed**。PR #6 整仓 CPU suite **447 passed in 72.47 s**。更新后的历史 transfer-trace 完整性测试只验证留存快照与 artifact manifest 内部哈希一致，不要求 2026-11-26 的 frozen source bytes 等于当前活跃代码；冻结报告本身未改写。既有 `f_lane_two_sector_fit_cpu_20261127_v1` 仍是修改前的冻结历史报告，不改写其源码快照或 `9/9` hashes；真实 Wilson 输入分母仍 `0/0/0/0`，没有新增 q/h/x、coverage 或 force evidence。后续所有物理边界保持不变：需 exporter/physics review、获准 raw `C_ij`、污染与误差收据后才进入 calibration；不读 sealed data、不启动 GPU/QUDA，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-27 Wilson C-lane 报告绑定 snapshot helper

source-map audit 发现 C-lane open-development generator 通过 `SourceByteSnapshot` 读取三份输入，却未把 `core/source_integrity.py` 写入 protocol 的 `analysis_source_sha256`，也没有随报告保留 helper bytes。现加入 source hash、`snapshot_core_source_integrity.py` 和 artifact manifest 条目。随后发现 generator 对代码文件分别“先 hash、后复制”，两次文件读取之间有源码变化的竞态；现改为在读取任务输入前逐一捕获代码文件，且每个文件只读一次，再从同一份 captured bytes 计算 digest 和写入 report snapshot。回归测试在源码首次读取后立即改写原路径，并要求 input reader 运行前源码捕获已经完成；报告 digest、归档源码 bytes 和 manifest 必须仍来自同一份捕获字节。`tests/test_wilson_source_snapshot_reader.py` **3 passed in 0.52 s**；PR #6 全仓 CPU suite **448 passed in 72.61 s**。

文字流程：`captured development inputs -> capture each analysis-source byte string once -> hash and retain that same byte string -> protocol source map + report manifest -> integrity test`。这只修复后续生成报告的代码身份链；未重跑或改写旧版 C 报告，也没有新增 Wilson measurement、独立 dependence/coverage receipt 或 F-lane contamination evidence。C 仍是 finite-`T` Creutz，F 仍是 ground-state static force；两条 lane 保持分开及 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读 sealed split、不运行 GPU/QUDA。

### 2026-11-27 two-sector full-covariance GLS 与 q/h/x delta 区间 pilot

在 `f_lane_two_sector_fit_candidate.py` 增加可选 `regularized_full_covariance` 拟合：从同一 96-block、180-component 的 captured matrix snapshot 估计 block-mean covariance，固定 25% diagonal shrinkage 和 `1e-10` relative eigenvalue floor，经 Cholesky whitening 最小化完整 Hermitian residual；由 whitened Jacobian information 计算参数协方差，再用有限差分传播到 72 个 q/h/x 分量，同时输出单侧 97.5% pointwise 与 95% Bonferroni-72 normal upper。原 diagonal 路径保留为同字节对照。新增[对照报告](f_lane_two_sector_gls_20261127_v1/README.md)、[逐 cell CSV](f_lane_two_sector_gls_20261127_v1/qhx_comparison.csv)和[标准化误差图](f_lane_two_sector_gls_20261127_v1/standardized_errors.png)，协议、源码快照及 artifact hashes 同包保存。

本次同一合成 panel 上两个 fit 都是 `45/45` full rank。Jacobian condition number 从 diagonal 的 `1.235e5` 降至 GLS 的 `6.539e4`，GLS 的拟合统计量为 `238.31`；两个 chi-square 使用不同 residual metric，不可直接互比，且均未做有限样本 GOF 校准。协方差来自 `96<180` 个 block，原始 covariance 确实 rank-deficient，固定 shrinkage 只是得到正定数值 metric。单个已知真值 panel 中，pointwise upper 包含 `56/72` 个 q/h/x truth，Bonferroni upper 包含 `64/72`；这不是重复抽样覆盖率，但足以提示当前 delta 区间不应接认证门。图的纵轴是 `(estimate - truth)/GLS delta SE`，低于相应 cutoff 的点表示该单侧上界没有包含本次 toy truth。

```text
同一 immutable synthetic NPZ -> diagonal fit 与 shrinkage-GLS fit -> Jacobian delta covariance -> 72 个 q/h/x 上界 -> 一次真值包含诊断 -> physical gate abstain
```

`tests/test_wilson_f_lane_two_sector_fit_candidate.py` 当前定向 **6 passed**；此处新加的测试覆盖目标模式校验、covariance shrink/floor diagnostics、72 项区间的次序以及仍为 diagnostic-only。已知边界：这里的 72 项共享拟合参数并相互相关；delta 法把估计 covariance 当作固定量，未传播 covariance 估计误差、block dependence、优化器/模型选择或 state-count uncertainty；只有一个正好匹配双态模型的 Gaussian panel，不能推出 pointwise 或 familywise coverage。

后续 CPU 校准不再扫描这个同一个 generator/seed。应冻结新 DGP 与独立 seeds，至少覆盖 omitted third vacuum/static levels、near-degenerate gaps、weak bare ground overlap、block AR(1)/unequal covariance；对失败 fit 与区间也保留完整分母，比较 delta、studentized 与全流程 block bootstrap 的 pointwise 和 72-term simultaneous coverage、弃权率、区间宽度及 Monte Carlo 误差。覆盖规则通过之前，不把此 candidate 接入 q/h/x reader 或 force gate。生产端点/source-sink/time-origin 约定、真实 `3x3 C_ij`、`N_t=32` 配对输入、reference force 与 contamination/error receipts 仍需外部数据及独立 review；C lane finite-`T` Creutz 不与 F lane 混合，状态继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不读 sealed split、不运行 GPU/QUDA。

### 2026-11-28 F-lane 遗漏静态态的独立重复面板覆盖诊断

为把上一节单面板 `48/72` 与 `52/72` 的包含计数升级为真正的重复抽样诊断，新增 [`f_lane_two_sector_omitted_coverage_diagnostic.py`](f_lane_two_sector_omitted_coverage_diagnostic.py) 和[完整图文报告](f_lane_two_sector_omitted_coverage_20261128_v1/README.md)。固定同一已知 `2 vacuum × 3 static` finite-`N_t` 谱作为 truth、拟合模型仍为 `2×2`，每 panel 96 个独立 Gaussian blocks、相对噪声 `0.003`；24 个独立随机流使用 `default_rng(2026112800 + panel)`，不依结果调拟合窗、shrinkage 或区间。每 panel 用同一 regularized full-covariance GLS、固定 25% diagonal shrinkage / `1e-10` eigenvalue floor、45 参数 three-start fit；输出 72 项 q/h/x 单侧 97.5% pointwise 与 Bonferroni-72 95% family upper。24 份 raw NPZ/manifest 共用一份 lane contract，另保存 panel/cell 摘要 CSV 与 72 个 fit-start 记录；source snapshot `11/11` 与 artifact manifest `68/68` SHA-256 均匹配。

**结果：**拟合分母 `24/24/0/0`，全部 full-rank 候选；三起点优化总分母 `72/72/0/0`；q/h/x interval cells `1728/1728/0/0`，24 个 raw matrix hash 全异。72 项 pointwise upper 的 pooled 描述性包含为 `1178/1728=68.17%`；按独立 panel 聚类平均为 `68.17%`，t-based 95% MC 区间 `[65.42%,70.92%]`。分项 panel-cluster 平均覆盖：q `15.97%` `[10.59%,21.36%]`，h `92.19%` `[89.53%,94.85%]`，x `96.35%` `[92.79%,99.92%]`。**Bonferroni-72 同时上界没有任何一 panel 覆盖全部 72 个 truth：`0/24`，Wilson 95% MC 区间约 `[0%,13.80%]`，远低于 nominal 95%。**中位 Jacobian condition number `1.61e4`，最大 `9.10e8`；full rank 并未保证良好条件数。图表并列显示每 cell 有符号估计偏差和按 panel 聚类的覆盖；同 panel 72 cells 不被当成独立样本。

![遗漏态重复面板覆盖与估计偏差](f_lane_two_sector_omitted_coverage_20261128_v1/repeated_panel_coverage.png)

文字流程：`冻结 2×3 finite-Nt truth + 2×2 拟合/区间 -> 24 个独立 seed panel × 96 blocks -> same-snapshot GLS -> 72 个 q/h/x upper 与 exact truth 对照 -> panel-cluster pointwise / familywise coverage + MC 区间 -> F 认证门 abstain`。

这个结果限定于单一 omitted-third-static-state truth、iid Gaussian block 噪声和当前 fit/delta 规则；它足以否定“此 2×2 delta upper 已对该失配情景稳健”的主张，但不代表所有 Wilson spectrum 或更完整 state model 都会欠覆盖。`n_panel=24` 令 familywise Monte Carlo 区间仍宽；需用独立、预冻结的更多 panel 与 DGP strata 确认覆盖/停止规则，再比较 2×3 recovery、profile likelihood 与全流程 moving-block bootstrap，并记录失败、条件数、区间宽度及 abstention。不得用同一 24 panels 调 shrinkage 或重新宣称校准通过。

测试/验证边界：本轮运行诊断脚本并核对报告哈希，脚本 `py_compile` 与 `git diff --check` 通过；没有重跑 pytest 全集。所有输入均是新生成的 synthetic CPU 数据，无真实 `C_ij`、GPU/QUDA 或 sealed split。物理 measurement denominator 仍 `0/0/0/0`；有限-$T$ Creutz C lane 与基态静态力 F lane 仍分开，保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。后续真实生产仍需获准 raw `3x3` correlator、endpoint/source-sink 约定 review、matched-`N_t=32` thermal/mixed receipts、reference force/error budget 与独立统计/物理 review。

### 2026-11-27 双态拟合的遗漏第三静态态反例

为实际执行上段的第一种不同 DGP，新增[遗漏态图文报告](f_lane_two_sector_omitted_state_20261127_v1/README.md)和[逐 cell CSV](f_lane_two_sector_omitted_state_20261127_v1/qhx_comparison.csv)。输入仍是 96 个独立 Gaussian synthetic block，但生成器保留 toy 中全部 **2 vacuum × 3 static** states；被比较的 diagonal 与 regularized-GLS 拟合都仍固定为 **2 × 2**、45 参数/180 个实 Hermitian 分量、相同三组 starts。此处检验的是截断模型偏差，不是实际 Wilson spectrum。

两条路径都返回 `45/45` rank；GLS Jacobian condition number `1.346e4`，其未校准 GLS `chi2=18,921` 很高，但这里只把它当作模型失配提示而非正式 GOF 拒绝。用生成器完整 2×3 truth 核对拟合 q/h/x 后，单侧 pointwise upper 只有 `48/72` 项包含真值，Bonferroni-72 upper 只有 `52/72`；GLS 标准化绝对误差中位数/最大值约 `14.3/38.4`。图中许多 q 估值偏低约 20–40 个所报 delta SE，h/x 也显著偏高；因此 full rank、优化器收敛和形式上的 upper-bound 宽度均不能替代模型失配检查。

![遗漏第三静态态时的标准化 q/h/x 偏差](f_lane_two_sector_omitted_state_20261127_v1/standardized_errors.png)

文字流程：`2×3 known-truth finite-Nt trace + iid noise -> immutable snapshot -> diagonal/GLS 两条 2×2 fit -> q/h/x delta upper -> 与完整三静态态 truth 对照 -> 保留失配诊断并对物理 gate abstain`。一张 panel 的 `48/72` 与 `52/72` 只是本次真值包含计数，**不是覆盖率估计**，也没有以它调过拟合窗、shrinkage 或阈值。报告同步留存源码/输入快照和 artifact hashes。

这项 stress 使下一轮 calibration 设计更具体：独立重复 panel 要按事先冻结的第三态 gap/overlap 区间、near-degenerate 双激发、弱 ground overlap、vacuum-sector omitted state 与 AR(1)/unequal covariance 分层；每个 panel 同时记 chi-square/GOF、参数 rank/condition、fit failure、q/h/x 逐项及 familywise upper 覆盖、宽度与 abstention。需另外比较允许第三态或 profile/bootstrap 区间的恢复能力，不能只靠增加 GLS shrinkage 修补模型偏差。Wilson 全物理 boundary 仍未闭合，保持双 lane 分离、`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，不访问 sealed split/GPU/QUDA。

### 2026-11-28 F 覆盖报告的传递源码依赖补齐

对重复覆盖报告的 source manifest 做 AST import-closure 审计，发现报告已经 hash `f_lane_two_sector_gls_diagnostic.py` 与 raw-matrix reader，但没有包含它们实际导入的 `f_lane_two_sector_fit_diagnostic.py`、`gevp_overlap_object_diagnostic.py` 和 `gevp_t0_truncation_diagnostic.py`。现把这三项加入未来报告的 `SOURCE_PATHS`；静态复核当前 manifest 为 14 个源码/合同文件，14/14 存在并可 hash，递归本地 import closure 为 15 个模块（多出的一个是空 `tasks/wilson_loop/__init__.py`），没有遗漏的非空本地模块。新增 `tests/test_wilson_f_lane_omitted_coverage_source_manifest.py` 钉住三条容易漏掉的传递依赖，**1 passed**；`git diff --check` 通过。

文字流程：`覆盖入口 -> two-sector candidate/GLS + raw-matrix reader -> fit initializer 与 GEVP helper -> 14 个 source/contract bytes -> AST closure 无未列依赖 -> diagnostic-only`。既有 `f_lane_two_sector_omitted_coverage_20261128_v1` 是冻结历史结果，仍保留原 `11/11` source hashes 与 `68/68` artifact hashes；没有重跑 panel 或修改旧图表。真实 `C_ij` 输入仍 `0/0/0/0`，认证门仍 `1/0/0/1`；有限-$T$ Creutz C lane 与基态力 F lane 继续分开，`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 不变。后续不扩展同一覆盖 generator；只有独立校准输入、生产 exporter convention review、matched-`N_t=32` 污染/误差 receipts 与授权到位，才进入新的 calibration 或 production evaluator。

### 2026-11-28 F familywise coverage 的精确二项式样本量方案

基于上一节报告的 **0/24** 个 panel 同时覆盖全部 72 个 q/h/x truth，本轮不生成新数据，而是把后续独立 coverage panel 的停止门量化。把一个 outer panel 记为一次 Bernoulli 成功：只有当拟合成功、72 个 Bonferroni-72 上界全部生成且都覆盖已知 DGP truth 才算成功；fit failure 或 interval abstention 对验收计数按 non-success 处理，并另列完整 `planned/valid/failed/abstained`，避免只在成功拟合条件下报告覆盖率。72 个 cell 不能当作 72 个独立试验，二项式单位是独立生成的 panel。

对单一预注册 stratum，以单侧 Clopper–Pearson 下限 `Beta^{-1}(alpha; k, n-k+1)` 检验家族覆盖率至少 `0.95`。当前 `0/24` 的单侧 95% exact 上限为 `0.11735`；即使未来出现 `59/59` 全部成功，也仅刚足以使单一 stratum 的单侧 95% 下限超过 `0.95`，其对真实覆盖率 `0.98` 的检验功效只有约 `30%`。因此“全成功所需的最小 n”不能作为有足够功效的计划。

为避免五个预注册压力 stratum 的事后挑选，建议对 familywise coverage 的 5 个 strata 用 Bonferroni `alpha_s=0.05/5=0.01`。选取 `0.98` 作为有意义的规划备择值，并要求总体（五个 stratum 全部通过）功效至少 `80%`；可用并集界保证每个 stratum 的功效至少 `1-0.20/5=0.96`。精确二项式枚举得到每个 stratum `n=606`，须至少 `588/606` 个成功（最多 18 个 non-success）；单侧 CP 下限约 `0.95006`，在真实覆盖率 `0.98` 时单格功效约 `0.96102`，五格联合功效下界约 `0.805`。单格功效 80% 的较小方案 `398/格、388 成功`，联合功效只有约 `0.375`，故不作为主计划。这里 80% 是已声明备择 `p=0.98` 下的 power；若真实覆盖率只略高于 0.95，所需样本会大得多。

| 设计 | 每格 alpha | 每格 n | 最少全家族成功 panel | 真实 p=0.98 的每格 power | 五格总体 power 规则 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 单一 stratum、仅控制单格 5% type-I | 0.05 | 234 | 228 | 0.809 | 不适用 |
| 五格 Bonferroni、每格各有 80% power | 0.01 | 398 | 388 | 0.822 | 约 0.375（不够） |
| **五格 Bonferroni、并集界保证总体至少 80% power** | **0.01** | **606** | **588** | **0.961** | **至少 0.805** |

预注册的五格候选为：遗漏第三静态态、近简并双激发、弱基态 overlap、遗漏 vacuum 激发态、以及 AR(1)/不等协方差 stress。每格的真值参数与噪声机制仍须在独立生成前冻结；这里的 `606×5` 是样本量规划，不是新 calibration 结果，也不授权重跑既有 2×3 Gaussian generator。calibration/方法选择 panel 与 untouched validation panel 必须分开；若在验证集上同时比较多个区间方法，需在看结果前另作方法数校正，或只验证事先冻结的单一 procedure。

文字流程：`冻结五个 DGP strata 与独立 seed manifests -> 每 panel 形成一个“72/72 均覆盖且拟合有效”的二项结果 -> 每格以 alpha=0.01 的 exact CP 下限验 0.95 -> 每格至少 588/606 成功 -> 五格均过且完整失败分母可审 -> 才能说 synthetic familywise coverage 达到预设精度`。规划枚举分母 `3/3/0/0`（三种方案均计算，无数据 panel）；真实 Wilson 输入仍 `0/0/0/0`，不形成 gate evidence。下一次只有在新的预注册 DGP/外部校准输入能改变区间方法决策时才执行；现有 no-go 数值、旧图和 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 均保持不变。

### 2026-11-27 force-budget helper 的 q/h/x 键 fail-closed 补齐

对 [`force_budget.py`](force_budget.py) 的直接调用边界做静态检查时发现：上层 `force_summary_reader` 已要求 `qhx_corner_bounds` 精确包含 `q/h/x`，但底层可复用的 `propagate_force_budget` 只读取这三个键，会静默忽略调用方附加的未注册污染项。现将精确键检查下沉到底层 helper；带 `thermal_extra` 等未知项的直接调用现在报错，避免跳过未进入预算的系统项。计算公式、fraction、reference-force LCB 与物理 gate 均未改变。

文字流程：`qhx bound mapping -> 要求键集合恰为 {q,h,x} -> 每项两 kernel×四 loop-corner -> sum(log1p(bound)) -> 与候选 reference force LCB 比较`；附加键或缺项直接拒绝。`tests/test_wilson_force_budget.py tests/test_wilson_evidence_adapter.py` **29 passed**，覆盖新增未知键负例和现有 reader/gate 分母路径，`git diff --check` 通过。此项只关闭输入 schema 的旁路，不提供新的 `q/h/x`、有限-$N_t$ 热污染、模型截断或 force receipts；真实物理输入仍缺，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`NOT_READY/UNCERTIFIED`、`physical_score=null` 保持不变。

### 2026-11-28 F-lane q reader 的极端数值 fail-closed 补齐

对 `spectral_q_bound_reader.py` 的纯 CPU 输入边界做数值审计，发现 JSON 可含可解析的超大整数：将 overlap ratio 转为 float 时会抛出未捕获 `OverflowError`；两个各自有限的 overlap ratio 相加也可能让 `math.fsum` 溢出。Confidence allocation 中的超大整数同样可能越过内容校验直接抛异常。现将有限数转换统一变为可审计的拒绝路径，以 log-sum-exp 计算 `q(T)=Σ_i r_i exp(-ΔE_i T)`，并在最终上界超出有限浮点范围时返回 `ABSTAIN_F_SPECTRUM_Q_NUMERIC`。该返回保留完整 36 个拟合支持行分母，单列失败 q cell，并保持 `physical_score=null`；不将溢出值截断成有限值或当作成功。

文字流程：`immutable JSON bytes -> finite numeric/schema checks -> per-variant log-sum-exp -> finite q upper -> derive selected corners`；超大 JSON 整数在拟合行或 alpha metadata 阶段进入原有 failed/abstained 计数，超范围 q 上界则进入 `q_cell planned=8, failed=1, abstained=7` 并整体 abstain。新增负控分别覆盖超大 ratio 整数、有限输入相加溢出与超大 alpha；Wilson 定向 reader/evidence/force 测试 **41 passed**。随后当前 PR #6 worktree 的完整 `python -m pytest -q tests` **464 passed in 76.45 s**，`git diff --check` 通过。此项仅关闭数值异常逃逸边界，不证明 q 上游区间 coverage、正谱假设、h/x、有限-$N_t$ 污染、model truncation 或 reference force；生产输入仍 `0/0/0/0`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、双 lane `NOT_READY/UNCERTIFIED`、`physical_score=null` 不变。

### 2026-11-28 F-lane 下一轮独立五 strata 筛查输入（执行前冻结）

上一节 `0/24` familywise 覆盖已足以否定“当前 2×2 delta 上界在这一遗漏静态态 DGP 下稳健”，但不能说明失败只由遗漏态造成，还是同时受 near-degeneracy、弱 overlap、遗漏 vacuum 或 block covariance 影响。为让下一轮有明确的新判别目标，我自行冻结下列**合成压力设置**；它们是算法压力参数，不是项目实测能谱或物理先验：

| stratum | 完整 truth / 噪声的预冻结变化 | 可区分的问题 |
|---|---|---|
| S1 high-overlap omitted static | 每个 `R` 的 2-vacuum × 3-static truth 保持原 `V_n`；将 `n=2` 的全部 transition amplitudes `A[m,n=2,i]` 乘 `1.5`；2×2 fit 不变 | 较强遗漏静态贡献会怎样影响 `q/h/x` bias 与 family coverage |
| S2 near-degenerate static | `R=2: V=[0.44,0.94,0.965]`；`R=3: V=[0.59,1.07,1.095]`，其它 truth 同原型；2×2 fit 不变 | 近简并激发态能否由当前窗口/协方差拟合稳定区分 |
| S3 weak operator ground overlap | 两个 `R` 上，仅对 `operator_index=2` 将 `A[m,n=0,i=2]`（`m=0,1`）乘 `0.04`；其余 amplitude 不变 | 目标 overlap 接近小量时比值和 delta 误差是否失控 |
| S4 omitted vacuum state | truth 增加 `epsilon=[0,0.42,0.70]`；第三 vacuum sector 的 `A[2,n,i]=0.25 A[0,n,i]`；fit 仍限制 2 vacuum × 2 static | finite-`N_t` partition/thermal `h` 与 mixed `x` 中未建模 vacuum state 的影响 |
| S5 dependent unequal-variance blocks | 保持原 2×3 truth；96 个 block noise 采用 stationary `AR(1) rho=0.50`；按 `T={3,4,5}/{6}/{7}` 将 innovation SD 乘 `{0.5,1,2}`，生成后保持每块 `3×3` Hermitian | 当前 iid covariance-of-mean 和固定 shrinkage 在依赖、跨 feature 不等尺度下的覆盖表现 |

共同拟合与评分规则不变：96 blocks/panel、基准相对 noise fraction `0.003`（S5 的分层比例乘在其上）、`Nt={16,32}`、`R={2,3}`、`T=3..7`、两态 2×2 regularized full-covariance GLS、25% diagonal shrinkage、相对 eigenvalue floor `1e-10`、原有三 starts、72 项 q/h/x、pointwise one-sided 97.5% 和 Bonferroni-72 family 95% upper。**小筛查**每 strata 12 个独立 outer panels，seed=`2026112900 + 100*stratum_index + panel_index`（index 从 0 起），与旧 `2026112800..2823` 完全不重叠；报告 classification 固定为 `SYNTHETIC_SCREENING_ONLY_NOT_CALIBRATION`。不因筛查结果改模型、overlap、rho、noise 或 interval rule。

每个 panel 预期保存 raw NPZ/hash、fit-start/status/iteration/rank/condition、72 项全分母、q/h/x signed bias、逐项包含与 panel-level familywise event；图至少并列五 strata 的 familywise Wilson 区间和按 panel 聚类的 pointwise 区间，并标 95%/97.5% nominal line。文字流：`固定五类 truth/noise -> disjoint seeds -> 5×12 raw panels -> same-snapshot 2×2 fit -> 72 q/h/x intervals + P/V/F/A -> panel-cluster coverage / familywise Wilson + condition-number plot -> diagnostic-only`。任何屏幕图只用于定位额外失效机制；不能替代前一节 `n=606、至少588 successes/stratum` 的确认精度设计。

运行成本先用已存 open synthetic `panel_000` 单次完整三起点 fit 作了一次纯计时复核：`4.1325 s`，rank `45/45`。按此速率，`5×606=3,030` 个 panel 的完整设计约 `3.48 h`，还未计 source snapshot、绘图与高失败成本；`5×12=60` 个初筛约 `4.1 min`，也只是近似预算，不是当前报告中的已运行结果。因此本节只冻结新设置与停止规则，没有生成 panels；下一步实现可审 runner 后，先跑这 60 个 screening panels，若其方法结论不改变且完整面板成本/失败率过高，就停止并等待独立 review，而不声称 coverage calibration。所有工作仍仅 synthetic CPU；生产 raw `C_ij`、exporter convention、matched-`N_t=32` thermal/mixed receipt、force/reference error budget 与授权缺口不变，C finite-`T` Creutz lane 与 F ground-state force lane 保持分离，`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed split closed，不启动 GPU/QUDA。

### 2026-11-28 五 strata F-lane synthetic screen 已运行：q delta family 全格 no-go

完成上节 runner [`f_lane_two_sector_multistratum_screen.py`](f_lane_two_sector_multistratum_screen.py)，冻结参数见 [`protocol.json`](f_lane_two_sector_multistratum_screen_20261128_v1/protocol.json)，逐项结果与图文见[报告](f_lane_two_sector_multistratum_screen_20261128_v1/README.md)。基础 omitted-coverage generator 加入可选 stationary AR(1) 与 `T` 分层噪声尺度；原 iid 默认分支保留原随机数 draw 顺序。新 runner 临时变换 truth 后在 `finally` 中恢复模块全局，不改原始 spectrum 常量；每格使用 `2026112900 + 100*stratum_index + panel_index`，共 60 个独立 panel，明确标注 `SYNTHETIC_SCREENING_ONLY_NOT_CALIBRATION`。

**分母与共同方法：**拟合 `60/60/0/0` 有效/失败/弃权/计划，均为 Jacobian rank `45/45`；q/h/x interval cell `4320/4320/0/0`；raw matrix SHA-256 `60/60` 唯一；五格每格拟合 `12/12`、interval `864/864`。共同规则仍是 `2×2` full-covariance GLS、25% diagonal shrinkage、relative eigenvalue floor `1e-10`、3 starts、72 项 Bonferroni-72 family 95% upper。五格的 familywise 成功均 `0/12`，每格 Wilson 95% MC 区间 `[0.000,0.242]`；小 `n=12` 下该区间很宽，不能把观测到的零次成功解读为真实覆盖率为零。

| stratum | panel-cluster pointwise coverage `q/h/x` | median / max Jacobian condition |
|---|---|---|
| S1 强化遗漏静态态 overlap | `0.083 / 0.962 / 0.931` | `1.06e4 / 1.06e9` |
| S2 近简并静态激发 | `0.014 / 1.000 / 0.993` | `3.42e3 / 1.10e4` |
| S3 operator-2 弱 ground overlap | `0.271 / 1.000 / 0.986` | `8.70e3 / 7.51e4` |
| S4 遗漏第三 vacuum | `0.215 / 0.896 / 0.958` | `1.79e4 / 1.63e5` |
| S5 AR(1) + unequal variance | `0.174 / 0.927 / 0.934` | `1.95e4 / 8.64e8` |

![五 strata 覆盖区间与聚类点态结果](f_lane_two_sector_multistratum_screen_20261128_v1/screening_coverage.png)

![拟合条件数按 strata 展示](f_lane_two_sector_multistratum_screen_20261128_v1/condition_numbers.png)

![q/h/x signed bias 按 panel 聚类](f_lane_two_sector_multistratum_screen_20261128_v1/signed_bias_by_stratum.png)

**诊断读法：**q 是五格共同弱点，pointwise cluster mean 为 `0.014–0.271`；h/x 较高，但若干格仍低于 pointwise nominal 97.5%，因此没有一格达到 Bonferroni family event。S1/S2 的 q 覆盖尤其低；S2 条件数并没有上升到最高，提示单看 optimizer condition 不能解释漏态 q 失效。S4 的 h 覆盖降到 `0.896`，与遗漏 vacuum sector 对有限-$N_t$ thermal/mixed 项的压力方向一致。S5 的 q 覆盖仍只有 `0.174`。S3 valid-cell mean signed bias 为 `q/h/x=(0.425,0.106,0.466)`，而 median 分别约 `(-0.0035,0.0025,0.0020)`；最大绝对误差达 `q=7.66, h=2.77, x=8.68`，说明少量弱 overlap panel 出现重尾/比值失控。S1 与 S5 虽全部 full-rank/fit-valid，最大条件数仍分别达 `1.06e9/8.64e8`；“优化器成功”不足以作为数值稳定证据。以上只定位合成机制，不确定哪个新 interval 有效，也不允许据此调 shrinkage 或改 family rule。

文字流程：`协议固定五类 truth/noise -> disjoint seeds -> 60 份 raw Hermitian NPZ + source/input hashes -> 同一 2×2 GLS -> 每 panel 保留 rank/condition/starts/72 cells -> 按 panel 聚类的 q/h/x 区间 + familywise Wilson + signed bias 图 -> F gate abstain`。测试 `tests/test_wilson_f_lane_multistratum_screen.py` 与 source-map 回归 **9 passed**；随后当前 PR #6 worktree 完整 `python -m pytest -q tests` **482 passed in 76.57 s**；`py_compile`、`git diff --check` 通过。报告共 264 个 artifact entries，所有 root hashes 匹配；每个 child report 各 16/16 source hashes 匹配。报告文件约 14.2 MB，内含 60 份 raw NPZ。没有使用真实 `C_ij`、GPU/QUDA 或 sealed split。

**后续边界：**该 screening objective 已完成，保留 606/588 的 confirmatory 样本量门槛；不因这 60 个 panel 重复扫描或调参。按既有单 panel 计时，`5×606` 约 3.48 小时，必须等统计 reviewer 确认是否值得投入后再跑，且它也只能给 synthetic coverage，不闭合物理 F gate。production source/exporter convention、matched-`N_t=32` thermal/mixed receipts、reference force/error budget、授权与独立 review 仍缺；C lane finite-$T$ Creutz 与 F lane ground-state force 继续分开，production denominator `0/0/0/0`、certification gate `1/0/0/1`、`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 不变。

### 2026-11-28 有限-$N_t$ Creutz 代数 toy 的数值输入边界补齐

检查确认性 C lane 之外使用的纯代数 `finite_nt_toy.py` 时发现，其正谱 q/h/x、振幅与势输入通过裸 `float()` 转换：布尔和数字字符串会被默认为物理数，超范围整数会漏出 `OverflowError`；有限的超大 q/h/x 分别可接受，但直接先相加可能溢出，使原本有限的 `log(1+q+h+x)` envelope 变成无穷。现在只接受有限实数并拒绝 bool/string/complex/不可表示输入；对正的 q/h/x 项用缩放对数和计算 `log(1+Σ)`，并对最终 `log W` 的非有限结果 fail closed。

文字诊断：`q,h,x finite nonnegative -> scaled log-sum -> delta=log(1+q+h+x)`；其中 `q=h=x=10^308` 的数学 log-envelope 仍有限（约 709.3），现在不会先形成溢出的 `3×10^308`；布尔、字符串、`10**400`、complex 进入输入拒绝路径；过大有限势若导致 `log W` 非有限则拒绝。`tests/test_wilson_finite_nt_toy.py` **19 passed**，本轮 PR #6 全套 CPU tests **496 passed**，覆盖既有有限-$N_t$/Creutz 符号恒等式与新边界。此修正仅作用于 synthetic algebra helper，不产生生产 `C_ij`、有限-$N_t$ 污染界、reference force 或统计区间；Creutz C lane 与基态静态力 F lane 保持分离，生产仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed split closed。

### 2026-11-28 Wilson 数值入口接入共享 core

Wilson 的有限-$N_t$ Creutz toy 输入与 q/h/x→force-budget scalar 现复用 [`core/numerics.py`](../../core/numerics.py) 的 `as_finite_real`，因此 bool、字符串、complex、浮点溢出和 float64 无法精确表示的大整数在 task 计算前拒绝。task 层仍分别执行非负/正值、q/h/x 项、force 单位预算和 stable `log(1+q+h+x)` 检查。共享 helper 不把 dimensionless loop envelope 当 force receipt。

文字流程：`raw Wilson scalar -> shared finite-real/exactness check -> domain positivity/nonnegative check -> stable log envelope or force-budget propagation -> finite result or reject`。共享 core tests 与 Wilson finite-$N_t$/force-budget 定向测试合计 **86 passed**；PR #6 全套 CPU suite **513 passed**。C lane finite-$T$ Creutz 和 F lane ground-state force 仍分开，生产 `C_ij`、`N_t=32` thermal/mixed receipts、正 reference-force/error budget 和独立物理审阅仍未完成；不读 sealed split、不运行 GPU/QUDA，保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-28 Wilson source snapshots 覆盖共享数值转换

依赖闭包复核发现有限-$N_t$ 代数 toy 与 F-lane force-budget code 都已调用 `core/numerics.py`，但先前的合成诊断收据只标记调用方。现有新输出对有限-$N_t$ toy 的 `analysis_source_sha256` 加入共享 helper 和 toy 本身，并分别保留 `snapshot_core_numerics.py` 与 `snapshot_finite_nt_toy.py`；随机正谱 stress 的 `protocol.source_sha256` 同样记录 generator、toy 和 helper 三项并保留快照。F-lane force-budget diagnostic 的 `input_hashes` 加入 helper hash且输出源码快照；真实 force-summary snapshot reader 的诊断另记录 reader、force-budget helper 与 `core/numerics.py` 的分析源码哈希。

文字流程：`toy/stress/force-summary reader -> strict scalar conversion dependency -> source hash + retained helper bytes -> artifact manifest -> finite/force formula and explicit abstention state`。新增或更新的 finite-$N_t$、force-budget 与 reader regression 均由 PR #6 全仓 CPU suite 覆盖；当前 suite **515 passed**，`git diff --check` 通过。旧的历史报告与 hashes 未改写。这只使未来代码路径更可复核，不构成数据来源、finite-$N_t$ 污染界或生产 F-lane bounds 的证据。

**下一步交接：**新 C 报告需把实际 loop exporter、source/sink、时序、边界条件、kernel/stencil 和有限-$T$ correction 与冻结的 Creutz point 一起纳入 raw-source receipt；F 报告需从 matched-$N_t=32$ GEVP/thermal/mixed 输入导出独立 q/h/x 与 positive-reference force bounds，连同模型截断、统计误差、source identity 和 reviewer receipt 传播八个签名 loop corners。代码哈希不能替代这些物理 receipts；继续保持 C/F estimand 分开、`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 与 sealed inputs closed。

### 2026-11-28 archived Wilson producer 与当前 C reader 的兼容性审计

只读检查历史 `remotes/fork/dianjun@54f0e97` 的 `tasks/wilson_loop/measure.py`：measurement transaction 保存 `{split}.npz`、`{split}_provenance.json`、`{split}.commit.json`；NPZ keys 是 `ids/loops/protocol_hash/generation`，loop array 轴为 `(configuration,kernel,R,T)`；provenance 另记完整 protocol、dependency/kernel hashes、每配置 raw-gauge SHA、trajectory 和 loop-content SHA；commit marker 绑定 NPZ、provenance 与 aggregate loops hashes。`measurement_input_manifest` 在运行前做 split range、source hash、geometry/beta/seed 与 raw gauge hash 检查，但默认允许列表只有 `development/gap/validation`，要产 calibration 必须 protocol 明确加入 calibration split。

当前 `c_lane_snapshot_reader.py` 则要求三个 captured entries `manifest/loop_measurements/interval_summary`；NPZ key/schema、split/config/kernel/R/T axes 和 manifest SHA 都是新的严格合同。因此旧 producer transaction **不能直接送入**当前 C reader；代码树中虽有可重算的 C calibration reader，但没有把旧 `{split}.npz` 同字节映射成 canonical calibration manifest 与新 C loop-matrix schema 的 converter。F 的 old `measure.py` 也只输出 Wilson-loop measurements，不产生 raw 3×3 GEVP/overlap、matched-`N_t=32` thermal 或 mixed-sector `h/x` receipts，所以不能借转换补全 F bounds。

文字诊断流：`archived measure.py: npz + provenance + commit -> verify transaction hashes/generation and producer protocol -> require explicitly authorized calibration split + captured input manifest -> map producer axes/kernel ID to C (R=2,T=5 stout) point and four paired loops -> recompute interval under selected C contract -> canonical manifest/summary -> C gate`。这条链现在缺 converter、生产 calibration-format manifest/source-map、独立 coverage/dependence/review receipts；历史 producer 默认 split policy 不会被本轮静态审计改写。当前环境 `nvidia-smi` 不可用；本轮没有启动 GPU/QUDA、没有读取 gauge/loop/GEVP/thermal data，也没有改动 `production_data_authorized=false` 或 `sealed_confirmation_open=false`。

**下一步软件任务仍开放：**若要接此 legacy producer，应新增一个仅接收 `SourceByteSnapshot` 的 compatibility adapter，逐项验 NPZ/provenance/commit 与 captured input-manifest bytes、split opt-in、generation/dependency/kernel hashes、configuration IDs、R/T/kernel axes，再从同一 snapshot 派生 C summary；用 synthetic transaction 覆盖正控、snapshot 后改写路径、错 hash、缺文件、closed split、错 kernel/stencil、失败分母和 no-clobber。只有 adapter 输出与真实 exporter schema 经 reviewer 对齐后，才接 C gate；无生产 calibration input /授权 receipt 时仍保持本轮 status。C finite-$T$ Creutz 与 F ground-state force 继续分轨，物理 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-28 archived C producer adapter：CPU 软件路径闭合，真实旧协议安全拒绝

新增 [c_lane_legacy_transaction.py](c_lane_legacy_transaction.py)：只接受同一个 SourceByteSnapshot 中的四份输入——旧 {split}.npz、provenance、commit marker 与 HMC input manifest；不提供路径回退，也不读取 gauge 文件。它核对四个 captured SHA、NPZ/provenance/commit 互绑、旧 generation=fingerprint(measurement_spec) 与 protocol hash、五项 producer dependency 和 kernel hash，以及已留存的 archived source hash allowlist（[commit 54f0e97](https://github.com/Greyyy-HJC/LatticeArena/commit/54f0e97ba85b7f8f724c31d9f9d3512f040583a9)）。随后逐配置连接 configuration ID、HMC trajectory、raw-gauge SHA 与 loop-content SHA，再检查 beta/action/边界、所选 stout rho=0.10,n=5 和完整 R=1..4,T=4..8 stencil。只有 producer protocol 明确列出 measurement_splits: [calibration] 且调用者另显式传 calibration_opt_in=True 才继续。

适配器只在内存中生成当前 C schema 的 manifest/loop NPZ/interval summary，并交给相同的 C reader 重算一致性；reader 现允许只读三项 C 数据 bytes 做 diagnostic，完整 evidence gate 仍需原来的八项 source map、dependence/coverage/review/authorization receipts。输出永远是 LEGACY_TRANSACTION_ADAPTED_DIAGNOSTIC_ONLY、certified=false、physical_score=null。此 adapter 不写输出目录或文件，因此 no-clobber 测试不适用。依赖 hash 与固定 archived allowlist 相符仍只是内部身份声明；legacy transaction 本身没有 producer code bytes 或签名，因此 adapter 报告明确保留这一限制。

**静态旧协议结论：**审阅 54f0e97 保存的 protocol.json 与 measure.py 后，实际旧默认 protocol 不满足 adapter：measurement_splits 缺省时 producer 只允许 development/gap/validation；没有 calibration range/input-manifest 摘要和 action/boundary 元数据；R=[1,2,3] 缺当前 stencil 的 R=4，且 kernel list 只有 identity/APE、没有选定的 stout。故现有旧 transaction 不能被升级或重命名成 C calibration；它必须 ABSTAIN。合成正控只证明将来满足新 protocol 的 transaction 可无损映射，不表示任何真实 measurement 已兼容。

文字流程：

~~~text
4 captured files
  -> explicit calibration opt-in + source SHA checks
  -> commit / generation / protocol / pinned producer-code hash checks
  -> HMC manifest join: ID + trajectory + raw-gauge SHA
  -> per-ID loop hash + R/T/kernel/action/boundary checks
  -> derive canonical C bytes in memory
  -> current reader recomputes point and block-bootstrap hull
  -> diagnostic-only; full evidence gate and physical receipts remain separate
~~~

定向回归覆盖 snapshot 后改写原路径仍读取 captured bytes、缺失/坏文件的完整 4 项分母、错误 commit hash、未 opt-in、旧默认 split、缺少 R stencil、错误 kernel、HMC trajectory 不匹配；共 **7 个 adapter tests passed**，与 C snapshot reader/evidence tests 合计 **26 passed**。本轮整仓 CPU suite **532 passed**，py_compile 与 git diff --check 通过。上述正控完全由临时 synthetic transaction 构造，没有读取真实 C calibration、sealed split、GPU 或 QUDA。

**剩余 Wilson 工作：**adapter 的 software bridge 已完成，但真实 C-lane run 仍不能启用。下一步须先由 producer owner/reviewer 对 exporter 的 action、time/orientation、loop normalization、kernel bytes 和 calibration split 授权逐项签认；再由获准、非封存的 compatible transaction 提供四个 snapshot 输入及独立 dependence/coverage/review/authorization receipts，运行当前 reader 和八项 evidence gate。F lane 仍另需 matched-Nt=32 GEVP/thermal/mixed q/h/x、正 reference-force 下界和模型截断/误差预算。当前两个 lane 保持 NOT_READY/UNCERTIFIED、F=GROUND_STATE_FORCE_UNCERTIFIED、physical_score=null，sealed inputs closed。

### 2026-11-28 自批停止当前 F-lane delta-family 的 606-panel 确认跑

我按用户“自行批准、继续推进”的授权，基于已冻结的五-strata screen 做继续/停止决策。五格当前 2×2 GLS + finite-difference delta upper family 都是 `0/12` panel-level familywise successes；单格 95% one-sided Clopper–Pearson coverage 上限为 `1-0.05^(1/12)=0.2209`。若该 screen 的真实 familywise coverage 达到原确认设计的规划备择 `p=0.98`，观测到 `0/12` 的概率仅为 `0.02^12=4.096e-21`。因此**不批准**将 3,030 个 panels（5×606，旧计时估算约 3.48 h）用于确认这个已被 screen 强烈否定的同一 interval；`606` 与 `588/606` 门槛仍留作一个未来新候选方法的确认规则，不能再误读为本轮必须跑满的待办。这里是对当前 synthetic interval candidate 的 no-go，不是对物理 F estimator 或任何新方法的 coverage 结论。

图文诊断已经由 [`f_lane_two_sector_multistratum_screen_20261128_v1/README.md`](f_lane_two_sector_multistratum_screen_20261128_v1/README.md) 和 `screening_coverage.png` 给出：左侧 familywise 全部为 0/12，右侧按 panel 聚类的 q 点态覆盖在五格仅 `0.014–0.271`；S1/S2 的 q 失败、S3 的弱 overlap 重尾和 S4 的 h 退化均不能靠“fit valid / Jacobian full-rank”消除。停止当前确认跑可避免消耗 CPU 去精确估计一个已不具接受可能性的候选；不能据此调参或重用这 60 个 panels 为新 estimator 做最终校准。

后续只接受**新冻结的 estimator/区间规则**和新的 disjoint calibration seeds；优先考虑把生产可审计的正谱 q 上界、`N_t=32` thermal/mixed h/x 上界、模型截断界与 statistical interval 作为分开的非负项合成 force envelope。若这些项不能由独立输入给上界，则保留 `GROUND_STATE_FORCE_UNCERTIFIED` 并 abstain；不以增加拟合态数、修改 shrinkage 或重复扫描旧 seeds 来伪造覆盖改善。C lane 的 finite-`T` Creutz primary 继续使用现有 `R=2,T=5, spatial_stout_rho0.10_n5` 合同，不与 F 的 ground-state force 合并；缺生产 loop/reference/污染 receipts 时 C 也不升级。F/C 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-28 自批 Gaussian-parameter max-T 区间新 seed 筛查：候选 no-go

按用户“继续、自行批准”的授权，我没有把先前已筛否的 delta-family 直接送入 5×606 确认跑，而是先冻结一个不同区间候选及独立 seed 段：对原 regularized full-covariance 2-vacuum×2-static GLS 的 45 维拟合参数，从 inverse-whitened-Jacobian Gaussian 近似抽取每 panel 2,048 次，将每次变换成 72 个 `q/h/x`，用 72 项单侧 studentized 最大偏差的经验 95% 分位构造 simultaneous upper；相同 panel 上以 finite-difference delta + Bonferroni-72 作基线。DGP、拟合态数、shrinkage、fit window 和决策阈值均固定，seed 使用 `2026113400+100*stratum_index+panel_index`，与此前两组筛查不重叠。任何一次参数抽样产生非法 `q/h/x` 都使整 panel 区间弃权，保留完整抽样分母，不截断或修补 Gaussian tails。

运行产物为 [`f_lane_qhx_maxt_screen_20261128_v1/README.md`](f_lane_qhx_maxt_screen_20261128_v1/README.md)、[覆盖/区间宽度图](f_lane_qhx_maxt_screen_20261128_v1/coverage_and_width.png)、冻结的 [`protocol.json`](f_lane_qhx_maxt_screen_20261128_v1/protocol.json)、60 份 panel 原始 NPZ/manifest 和逐 panel `panel_result.json`。图文流程：`5 个冻结 DGP strata × 12 个新 seed -> 60 份 Hermitian 3×3 raw matrix -> 同一 full-covariance 2×2 GLS -> 72 格 delta 与 Gaussian-parameter max-T simultaneous uppers -> familywise 覆盖/宽度/弃权分母 -> 预设 no-go`。

| Stratum | Fit valid | Delta familywise | Gaussian max-T familywise | max-T 区间有效 | max-T 全 panel 弃权 |
|---|---:|---:|---:|---:|---:|
| S1 omitted static/high overlap | 12/12 | 0/12 | 0/12 | 10/12 | 2 |
| S2 near-degenerate static | 12/12 | 0/12 | 0/12 | 12/12 | 0 |
| S3 weak operator ground overlap | 12/12 | 0/12 | 0/12 | 12/12 | 0 |
| S4 omitted vacuum state | 12/12 | 0/12 | 0/12 | 11/12 | 1 |
| S5 dependent/unequal-variance blocks | 12/12 | 0/12 | 0/12 | 9/12 | 3 |
| **Total** | **60/60** | **0/60** | **0/60** | **54/60** | **6/60** |

所有 4,320 个 synthetic `q/h/x` cell fit-valid；parameter-draw 分母为 `planned=122,880, valid=117,346, failed=5,534, abstained=0`。6 个弃权 panel 的共同原因类型是非法变换 (`ValueError`)；它们集中在 S1/S4/S5，符合 Gaussian 参数近似在 overlap/模型压力下给出不受约束尾部的风险。由于协议规定任一 draw 无效即整 panel 弃权，不能把剩余有效 draw 当作有效 interval。每一格两个方法都 0/12 familywise 成功；单格 0/12 的 Wilson 95% Monte Carlo 区间上限约 0.2425，仍不足以给出校准判断，但远低于 screen 的 10/12 继续门槛。故冻结规则给出 **`NO_GO_FOR_THIS_GAUSSIAN_PARAMETER_MAXT_CANDIDATE`**，不批准把该候选投入 5×606 确认样本。

附图右侧的 median-of-stratum-median absolute upper widths（无量纲、只在 interval 有效格计算）是：`q` delta `9.26e-4` / max-T `9.37e-4`，`h` `1.85e-4` / `1.68e-4`，`x` `1.30e-5` / `2.80e-5`。这些是宽度比较，不是覆盖证据；尤其 max-T 的 `x` upper 更宽也没有改善 72/72 familywise containment。抽样协方差仍是局部渐近近似，不能抵消 omitted-state bias、弱 overlap、近简并、依赖 block covariance 估计误差或生产 exporter 约定错误。

定向回归 **13 passed**（45 参数协方差/抽样、非法抽样全分母、protocol seed/strata 锁定、72 项索引顺序、Wilson 边界和零成功图的渲染）；本轮 PR #6 worktree 全仓 CPU suite **539 passed in 80.91 s**，脚本 `py_compile`、`git diff --check` 通过。报告含 201 项 artifact hashes、11/11 source snapshot hashes；报告图在修复 Wilson 零成功端点的浮点舍入后由 60 个已保存的原 `panel_result.json` 重建，`reassembly_note.json` 逐项绑定并复核 60/60 panel-result SHA-256，没有重跑或改写数据。此轮仍纯 synthetic CPU，真实 Wilson measurement `0/0/0/0`，F force 不产生任何 gate evidence。

**后续方法工作：**不要通过截断 Gaussian tails 让当前候选“少弃权”，那会改变抽样分布且未经校准。若继续纯 CPU 方法研究，应新冻结一个 procedure 和另一组独立 seeds，优先比较 (a) 每个 block-resample 中完整重拟合的 dependence-aware bootstrap 区间；(b) 由 2-state/3-state 可接受谱族给出单独的 model-truncation envelope，再与 statistical upper 作保守合成；(c) 有边界约束的 profile/parametric bootstrap。记录每个 strata 的 72/72 containment、模型 GOF/秩/条件数、拟合与 transform 失败、弃权率和宽度。Omitted-state 覆盖必须由模型包络或显式高态输入处理，单纯改变参数协方差法不够。新方法只有在筛查阶段过预设门，才考虑另行审阅的 606×5 calibration；screen panel 不能再挪作确认数据。生产 C lane finite-`T` Creutz point 与 F lane ground-state force 保持分开，匹配 `N_t=32` raw `C_ij`、热/混合谱、positive reference force、污染/error budget、授权和独立 review 未齐之前，双 lane 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed data closed。

### 2026-11-28 有限时间正谱矩的基态力非唯一性构造

Gaussian-parameter max-T 失败后，先不再抽一组 MC panels，而是检查其缺口中更根本的 model-truncation identifiability。新增 [`f_lane_finite_time_ground_force_nonidentifiability.py`](f_lane_finite_time_ground_force_nonidentifiability.py) 和确定性图文报告 [`f_lane_finite_time_ground_force_nonidentifiability_20261128_v1/README.md`](f_lane_finite_time_ground_force_nonidentifiability_20261128_v1/README.md)。时间 slices 取当前 F candidate 的 `T=3…7`，半径取其 `R=2,3`。base 是 5 个正 transfer nodes × 3 个正交 operator directions，共 15 个正谱状态；alternative 在每个 R 增加一个正振幅低能 triplet，共 18 个状态。对每个 R，用五点 Vandermonde 方程调整原 5 个正权重，使 `C_ij(R,T)` 的全部 3×3 矩阵在五个测量时间完全相同。

数值诊断：十个 `(R,T)` 矩阵点全部有效、失败/弃权 `0/0`，最大相对矩阵差仅 `7.75×10^-17`；alternative 所有旧态权重仍正，最小为 `0.199998`。base 在 R=2、3 的基态能量均为 `a_t E_0=0.105361`，所以 lattice-coordinate ground force 为 `0.000`；alternative 的隐藏态能量为 `0.03, 0.08`，同一 force 定义给出 `0.050`。两 spectrum 从可见的 `T=3…7` 计算的 effective energies 与 force 仍完全重合，finite-time force 为 `0.000`。这是一个正谱 toy witness，不是生产力值，也不说明 hidden spectrum 在项目中真实存在。

![Same finite-time matrix data, different ground force](f_lane_finite_time_ground_force_nonidentifiability_20261128_v1/finite_time_force_nonidentifiability.png)

文字流程：

~~~text
5 positive transfer nodes -> 3x3 C_ij(R,T), R={2,3}, T=3..7
                                  | add tiny positive lower-energy triplet
V w_alt + epsilon v_hidden = V w_base; all adjusted old weights remain positive
                                  | exact finite-moment match (relative residual 7.75e-17)
same matrices / same measured effective energies -> ground force 0.000 vs 0.050
~~~

这构造说明有限时间的 3×3 正谱数据本身不唯一决定 `E_0(R)` 或 ground force；更一般地，只要有限矩向量位于正矩锥内部，就可加入足够小的正原子并微调旧正权重来保持所有已观测矩不变。令隐藏 transfer node 趋近 1、同时把振幅缩小，可在完全相同的有限采样值下继续降低未见态能量；因此有限时间 fit residual、Jacobian rank 或 q/h/x 参数协方差本身不给出生产所需的 overlap floor / gap receipt。

还计算了一个明确有条件、但很宽的 positivity-only 包络：若 production energy convention 另行保证每个谱能量 `a_t E_n>=0`，正谱给 `0<=a_t E_0(R)<=min_{T=3..6} a_t E_eff(R,T)`。本 toy 的每个半径上界均为 `0.194949`，故 `R=2→3` ground force 只能收窄到 `[-0.194949,+0.194949]`，宽度 `0.389898`；它包含 `0` 与 `0.05` 两个不可区分的 ground force。该非负能量约定需检查是否与 production 的静态能量减法/归一化一致；若不成立，此区间不能引用。这个 broad envelope 不证明达到 Wilson contract 的 1% model-truncation budget，正 reference force 仍缺，故不据此通过或失败物理门。

输出保存五个时间的两组 3×3 矩阵、逐 `(R,T)` CSV、冻结参数、源码快照、协议、图和 artifact hashes。定向测试 `tests/test_wilson_f_lane_finite_time_nonidentifiability.py` **4 passed**，覆盖矩阵完全匹配到浮点精度、所有矩阵 Hermitian positive definite、旧谱权重为正、effective-energy 观测重合但基态力不同，以及带 `E_0>=0` 前提的宽力区间。未做 Monte Carlo、未读 `C_ij`/GEVP/thermal/sealed bytes，未启动 GPU/QUDA；Wilson C/F 两 lane、`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 不变。

**下一步方法工作：**不要再用不加限制的有限时谱拟合宣称 model-truncation bound。若继续纯 CPU 推进，先把独立 gap/overlap 限制作为显式条件变量，审计 [`ground_state_bound.py`](ground_state_bound.py) 与 `spectral_q_bound_reader.py` 的 q envelope 如何连接有限时间数据，再给出“给定 Q_max、Delta_min 后”的力区间并和 force budget 的 1% 门逐项对照；无这些外部限制时，模型截断项应保持缺失/ABSTAIN。C-lane finite-T Creutz 的 `R=2,T=5,spatial_stout_rho0.10_n5` 与 F-lane ground-state force 仍分开，真实 exporter、thermal/mixed h/x、正 reference-force、授权和独立 review 仍是物理门。

### 2026-11-28 条件 Q/gap 力区间与 F estimand 对齐

按上一节执行条件 Q/gap 屏查，新增 [`f_lane_gap_overlap_force_screen.py`](f_lane_gap_overlap_force_screen.py)、8 项聚焦测试与[图文报告](f_lane_gap_overlap_force_screen_20261128_v1/README.md)。正谱假设给出

```text
b_kR(T) = log1p(Qmax_kR * exp(-Delta_min_kR * T))
E0(R) in intersection_{k,T}[Eeff_kR(T)-b_kR(T), Eeff_kR(T)]
F_abs in [L_E0(3)-U_E0(2), U_E0(3)-L_E0(2)] / DeltaR
|delta F_eff(T=5)| <= sum_{kernel,R} b_kR(5)
```

本合成单激发态 fixture 取共享 `E0(R=2,3)=(-0.25,-0.05)`、四角 overlap ratio `0.08–0.20`、gap `0.25–0.45`；它没有用 `E0>=0` 假设。显示条件 `Qmax=0.25, Delta_min=0.20` 给出的绝对力区间是 `[0.128243,0.267936]`，包含真值 `0.20`。选定的 reference-force toy 下界为 `0.20`，所以 1% proxy-error 预算是 `0.002`。`T=5` finite-time effective-energy 的 stout-minus-identity 差为 `-0.008225`（真基态差为零），实际 toy 偏差已是预算的 `4.11×`；四角条件上界 `0.351933` 是预算的 `175.97×`。在 3,721 个 Q/gap 网格点中，495 点满足本 fixture 的 Q/gap 前提；这 495 点全部产生有效区间且覆盖解析 toy 力，但 **0/495** 达到 1% proxy-error 门。该网格是确定性敏感度图，不是 Monte Carlo coverage。

同时发现并明确区分 F 量：当前 `lane_contract.py` 将 lane F 定义为 `stout - identity` ground-state force，而不是单个 kernel 的绝对静态力。共同 transfer matrix 下，各 smearing operator 的 `E0(R)` 相同，真基态差恒为零；上一节有限时反例改变的是**绝对**力，两套谱中的 kernel 差都仍为零。因此该反例不证明已选 kernel-difference 的不可识别性，也不能直接充当 joint-fit model-truncation 误差。新增回归直接核对这一点。新屏查的四角式只界定 `T=5` effective-energy proxy 的激发态 bias，**不是**当前 joint multi-state fit estimator 的误差/覆盖界。

报告保存每个 kernel/R/T effective energy、3,721 行条件网格、固定 toy truth、图、原公式源码快照和哈希；4/4 kernel-radius 角点有效，失败/弃权 0/0；8/8 artifact 与 3/3 source SHA-256 匹配。聚焦测试 **8 passed**；PR #6 全仓 CPU suite **551 passed in 78.10 s**。后续可继续做 CPU 的 estimator-specific bridge：用 joint-fit 生产候选在新冻结的正谱/遗漏态 fixtures 上，逐样本对照拟合所得 stout-minus-identity force 与上面的 effective-energy proxy；只有在 source estimator、噪声/协方差与 failure denominator 对齐后才能评价其覆盖。不得将该 proxy 条件界直接移植到 joint fit，也不能把 toy 的 `Qmax/Delta_min` 当生产 receipt。Wilson 仍为 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed 输入未读取。


### 2026-11-28 F lane 主量更正：绝对 stout 基态力，不再用 operator 差作主量

源码审阅发现当前 `f_lane_two_sector_fit_candidate.py` 对 identity、APE、stout 三个算符共用同一组 `static_energies_by_R`。因此在这个 joint-spectrum 模型里，

```text
F_stout = U0_stout(R=3) - U0_stout(R=2)
F_identity = U0_identity(R=3) - U0_identity(R=2) = F_stout
F_stout - F_identity = 0  # 由共享谱结构固定，不是数据检验结果
```

旧合同把 F primary 写成 `F_stout - F_identity`，会令拟合目标按模型设计恒为零；这不符合用户选择的“基态静态力”。此前 finite-time witness 改变绝对力、而 kernel 差仍为零，也不能支持旧差值的 model-truncation 结论。本节据此**替代上文当作当前规则的 kernel-difference 文字**；已生成的旧报告与 source snapshot 留作历史记录。

当前方法合同改为 midpoint `R=2.5` 的**绝对 stout 离散基态力** `U0_stout(3)-U0_stout(2)`。Identity 保留独立两项 stencil，角色是同一 action/static-source transfer spectrum 下的算符一致性诊断；不从主力中相减。拟合结果现在显式带 `force_estimand_diagnostic`，标出绝对 stout 力、由共享谱结构产生的 identity 对照、差恒零是结构性约束，以及不具备校准不确定度。它是方法输出字段，不是生产力值或独立交叉验证。

这项 operator-independence 判断以 identity/stout 只改变空间 trial operator、而不改变静态源传播 Hamiltonian 为前提。若生产 smearing 实际进入 temporal/static-source action，须由 exporter/action receipt 和独立 review 先证明 transfer matrix 相同；否则 identity 结果不能充当同谱一致性检查，需重新定义 comparison estimator。

主量的 q/h/x 力误差只传播 stout 的四个 `(R,T)` 角：`(2,5),(2,6),(3,5),(3,6)`；identity 的四角继续留在 q-envelope / 比较诊断，但不双倍计入主预算。若每角原始 component bound 都是 `c`，合同预算为 `4 log(1+c) <= epsilon*f_L`，故 `c <= expm1(epsilon*f_L/4)`。identity–stout 的旧 8 角 helper 仍保存为明确标注的比较上界，不再接入 absolute-force primary reader。force summary schema v3 现在要求 stout 点估计、正的 stout 区间端点、正 force-scale 下界和统计半宽；下界必须不超过 stout 区间下端，半宽必须等于估计值到两个端点的最大偏差。q/h/x 输入仍明确携带 stout、identity 两行各四角；reader 仅取 stout 行做主预算，并把 identity 行传播另存 comparison diagnostic。

新增[绝对力预算图文包](absolute_force_budget_20261128_v1/README.md)与[合同结构图文报告](lane_contract_diagnostic_20261128_v10/README.md)。前者有 50/50 个确定性公式敏感度点、0 failed/abstained；它不是 Monte Carlo coverage。`f_L=1` 时，若误把 q/h/x 的 1.5%/1.5%/1% 当作每角原始上限，四角主力相对 envelope 分别约为 5.96%、5.96%、3.98%；联合 `sum log(1+q+h+x)` 的 exact-log 上限为 15.69%，分量因子化上限为 15.89%；后者连同 model 1% 和统计 5% 后总上限约 21.89%，超过 10% 线性总预算。反解得到 q/h/x 的单角上限约 `0.003756 / 0.003756 / 0.002503`。这些只是公式说明，未代入生产测量。合同报告的所有结构 fixture/hash 检查通过，通用物理 RunState 仍为 `5/0/0/5` abstained，`physical_score=null`。

定向 tests **73 passed**；本轮全仓 CPU tests **557 passed in 83.44 s**。没有读取 Wilson `C_ij`、GEVP、sealed split，没有申请或运行 GPU/QUDA；因此这次只修正软件合同和 synthetic 代数诊断。C lane 的有限-$T$ Creutz 保持不变，F=`GROUND_STATE_FORCE_UNCERTIFIED`、两 lane `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一个可执行工作包：**(1) 在获准的 open calibration split 上，由生产 exporter 输出带 source/sink、time-origin、边界、smearing 与 `C_ij` 轴约定的 stout/identity `R=2,3; T=3…7; N_t=16,32` 矩阵，并提供可复核来源与 block 关联；(2) 独立校准 stout 绝对力 interval 与正 force-scale lower bound，保留每个 bootstrap draw 的失败和依赖来源，不能把 toy 的 30,000 draws 当覆盖证明；(3) 对 q 24 变体、匹配 `N_t=32` 的 h、mixed x、4 个 stout model-truncation cells 分别给经审阅的 upper bound 与哈希；(4) 在校准/盲化的独立样本上检验 identity 与 stout 力一致性、覆盖率和四角 force-unit 误差预算；(5) 另行取得独立 review、生产/GPU 资源和 confirmation 授权。缺任一项仍必须 abstain，不因 schema、fixture 或全套测试通过而升级物理状态。

### 2026-11-28 绝对 stout 力区间的 joint-fit estimator bridge：遗漏态屏查未通过

修正旧“stout-minus-identity 力”estimand 后，补上与当前主量一致的估计器级 CPU 检查。`f_lane_two_sector_fit_candidate.py` 现从 45 维 two-sector fit 参数中解析求得

```text
F_abs = E0(R=3) - E0(R=2),   Delta R = 1 spatial lattice step
dF/dp = -sigmoid(p_E0,R2) e_R2 + sigmoid(p_E0,R3) e_R3
Var(F_abs) ~= grad(F_abs)^T Cov(p) grad(F_abs)
```

并在 regularized full-covariance GLS 模式输出 inverse-whitened-Jacobian covariance 下的双侧 95% normal delta interval。解析梯度已用有限差分核验；定向回归 **17 passed**，当前全仓 CPU suite **559 passed in 81.39 s**。字段明确标为 asymptotic diagnostic、`finite_sample_coverage_calibrated=false`，不为 diagonal fit 凭空补 interval，也不产生 physical score。

新 seed screen 见[图文报告](f_lane_absolute_force_coverage_20261128_v1/README.md)及[逐 panel 区间图](f_lane_absolute_force_coverage_20261128_v1/absolute_force_intervals.png)。冻结设置为 24 个独立 RNG panel、每 panel 96 blocks、相对噪声 0.003、2-vacuum×3-static 正谱 truth 拟合 2×2 模型、seed `2026113600 + panel_index`；toy 绝对力真值为 lattice-unit `a_t ΔE0=0.15`，`ΔR=1`。24/24 fit 与 interval 均有效，失败/弃权 `0/0`；只有 **4/24** 个 delta interval 覆盖真值，observed containment `0.1667`，valid-panel Wilson 95% MC interval `[0.0668,0.3585]`，median interval width `5.61e-4`。所以该 delta interval 在这个固定 omitted-static-state 设计下明显低估真实误差；不能把它接入 force summary reader，也不能把这 24 panel 当一般覆盖率证明。相同面板的 q/h/x 72-term Bonferroni 全族覆盖为 `0/24`；cell 相关，不能按 1,728 cells 当独立样本。

图示含义：蓝点 interval 包含 exact toy truth，红点未包含；点的散布与极窄误差棒显示估计协方差不能吸收 omitted-state bias。报告保留拟合输入、panel hash、协议、逐 panel CSV、源码快照；artifact hashes **74/74**、source hashes **16/16** 验证通过。该 screen 是一套 DGP 的反例性诊断，既非生产数据也非完整校准，未访问 `C_ij`/GEVP/sealed split，未运行 GPU/QUDA。

本结果取代上文“将 joint-fit stout-minus-identity 力与 effective-energy proxy 比覆盖”的下一步建议：当前 primary 是绝对 stout 力，proxy 的差值界不适用。若继续纯 CPU 方法研究，应冻结新 procedure 和独立 seeds，把统计误差与 model-truncation 分开；优先用对 primary force 的 full refit block bootstrap，并对可接受 2/3-state 谱族做单独 profile/envelope，再在至少 near-degenerate、weak ground-overlap、omitted vacuum 和 dependent/unequal-variance strata 同时报告 family coverage、宽度、拟合秩/条件数、failure/abstain 分母。不要靠截断 Gaussian 参数尾部、复用已看 panel、或只增拟合态数来宣称校准。若该 CPU screen 也失败，则停止方法扫描，等待带来源与独立审阅的 open-calibration exporter receipt。

F lane 仍需生产 `C_ij`/source-sink/time-origin/边界/时序约定、匹配 `N_t=32` thermal/mixed q/h/x、绝对力与正 force-scale 独立区间、模型截断 envelope、误差预算、独立 review 与运行授权。C lane finite-`T` Creutz primary 不变。当前 Wilson 两 lane `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed data closed。

### 2026-11-28 绝对 stout 力 full-refit moving-block bootstrap：小样本屏查

继续检验上一节 delta undercoverage 后，新增[`full-refit MBB 屏查`](f_lane_absolute_force_bootstrap_20261128_v1/README.md)、[区间图](f_lane_absolute_force_bootstrap_20261128_v1/absolute_force_bootstrap.png)和[`f_lane_absolute_force_bootstrap_diagnostic.py`](f_lane_absolute_force_bootstrap_diagnostic.py)。每个 panel 使用 96 个有序 AR(1) block、`rho=0.5`、相对噪声 `0.003`、新 seed `2026113800 + panel_index`；主估计仍按 regularized full-covariance 2×2 GLS。每 panel 做 39 次长度 8 的 circular moving-block resample，每次完整重拟合 45 参数 GLS；任一 refit 失败就让整条 percentile interval 弃权，不删失败 draw。`B=39` 的 equal-tail 95% rank 是 `(1,39)`，所以该区间实际上是 bootstrap 极差，尾部极粗，明确只作方法筛查。

结果：外层 panel/完整拟合 **6/6** 有效；bootstrap refit **234/234** 有效，失败/弃权 `0/0`；6 个 MBB 区间均有效。相同 outer panels 的 delta 正态区间覆盖 **3/6**，MBB 极差区间覆盖 **6/6**。MBB median width 为 `0.002600`，delta 为 `0.000498`（约 **5.2 倍**）；当前证据只能说明这个小样本 DGP 下更宽的重拟合区间包含 toy 真值，不能称为校准成功。该生成 truth 仍为 2-vacuum×3-static，而被拟合模型固定为 2×2；full refit 不能消掉遗漏态模型偏差，也没有覆盖更近简并/弱 overlap/遗漏 vacuum/异方差多 strata。

测试与复现：bootstrap helper / hash-bound resample reader 测试 **4 passed**；报告保存六个 panel 的 raw matrices、234 条 bootstrap fit receipt、图、协议和源码快照；artifact hashes **28/28**、summary source hashes **9/9** 已核验。图中的 delta 区间大多很窄；MBB 极差区间明显较宽，六个都跨过 toy 真值。无真实 Wilson 输入、GEVP、sealed split、GPU 或 QUDA。

本项把 full-refit bootstrap 从方法建议推进为有分母、图和原始 resample 结果的执行屏查，但没有闭合 statistical coverage。下一个纯 CPU 方法项应对当前**绝对力**做 2-state/3-state profile 或受约束谱包络，分离 bootstrap sampling width 与 omitted-state truncation envelope；至少在 near-degenerate、weak-ground-overlap、omitted-vacuum 和 dependent/unequal-variance strata 上用新 seeds 检查。不得把“6/6”或 `B=39` 极差当 95% 覆盖证明，也不把 q/h/x 参数抽样近似重新接到 primary force reader。

生产 exporter/action convention、open calibration 授权、匹配 `N_t=32` thermal/mixed q/h/x、独立 force/reference 误差预算、模型截断 receipt 与 independent review 仍未提供；因此 F=`GROUND_STATE_FORCE_UNCERTIFIED`，Wilson 两 lane `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 matched-`N_t=32` 二/三静态态点包络屏查

为检查 MBB 的统计宽度能否与遗漏静态态偏差分开，新增 [`f_lane_absolute_force_state_count_envelope_screen.py`](f_lane_absolute_force_state_count_envelope_screen.py) 和[图文报告](f_lane_absolute_force_state_count_20261128_v1/README.md)。固定 12 个新 seed `2026114000+i`；每 panel 96 ordered blocks、stationary AR(1) `rho=0.5`、相对噪声 `0.003`。每个 panel 并排运行当前 full finite-`N_t` 2-vacuum×2-static primary fit，以及只用 matched `N_t=32,T=3…7`、逐半径独立的 2-state/3-state positive-spectrum GLS。state-count 点包络只取两个估计值的 min/max，拟合缺失时整 panel 弃权。

数据流：`fresh 2-vacuum×3-static toy matrices -> full finite-Nt 2×2 primary -> Nt=32 per-R 2/3-state fits -> absolute-force point span + residual plot -> preserve panel matrices, fit diagnostics and hashes`。图左同时画精确 toy truth、两个 state-count 点估计及其跨度、full finite-`N_t` primary；图右比较两个 `N_t=32` 模型的 reduced-chi-square 分布。

12/12 个 envelope panel 有效，四组逐半径模型拟合各 24/24 full-rank；点跨度含真值 5/12，median span width `0.0013620` lattice units。该 `5/12` 是对点估计跨度的描述，不是区间覆盖。3-state matched-`N_t=32` 拟合 median mean reduced chi-square 为 `4.13`，2-state 为 `152.99`，显示该 toy 中删掉第三态会严重恶化谱拟合；但两种拟合的力点仍围绕 `0.15`，这不构成 truncation bound。图文/数据包保存逐 panel 原始矩阵、主拟合与各 R/state-count residual/秩/条件数、协议、源码快照；artifact hashes **40/40**、source hashes **10/10** 匹配（lane contract 以单份共享文件保存）。新增 helper 的定向测试 **4 passed**；完整 PR #6 suite 在后续跨任务回归记录。

**方法裁决：**`Nt32 per-R` 2/3-state 点估计跨度不作为主力的 model envelope，也不接入 force summary reader。它没有 model 内统计不确定度，并且观测时间/真空态假设与主 `Nt=16,32`、2-vacuum joint estimator 不同；此外同一 omitted-state toy 仅 5/12 点跨度含真值。因此当前这个简化候选为 **NO-GO as a force uncertainty bound**。下一个纯 CPU 的实质工作是把第三静态态加入同一 finite-`Nt` two-vacuum primary forward model，先做单 panel noiseless identity、秩/可识别性与初始化负控，再决定是否开展新 seed screen；不再重复当前 `Nt32` 点跨度网格。生产 `C_ij`、thermal/mixed q/h/x、正 force-reference、独立 model-truncation/误差预算、授权与 review 仍缺，F=`GROUND_STATE_FORCE_UNCERTIFIED`、双 lane `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 estimator-matched有限-$N_t$ 2-vacuum×3-static pilot

为回应上一节“`N_t=32` 简化模型不能界定 full finite-`N_t` primary”的方法裁决，新加 [`f_lane_three_static_two_vacuum_candidate.py`](f_lane_three_static_two_vacuum_candidate.py)：在原 trace

```text
C_ij(R,T;Nt) = Z(Nt)^(-1) Σ_(m=0..1,n=0..2)
               exp[-eps_m (Nt-T)] exp[-V_n(R)T] A_(mn,i) A*_(mn,j)
F_abs = V0(R=3)-V0(R=2),  ΔR=1
```

中增加第三静态态，保持两真空态、`Nt={16,32}`、`T=3…7` 和同一绝对 stout 力 estimand。参数化用正 softplus 能量增量保持能级顺序，拟合全协方差 3×3 Hermitian 组件，3 组多起点全留存。另有单 panel [图文 pilot](f_lane_three_static_fit_pilot_20261128_v1/README.md)：96 blocks、seed `2026114101`、stationary AR(1) `rho=0.5`、相对噪声 `0.003`。

图左的六个 2×3 static energies 与注入 truth 近重合；图右 current 2×2 primary point 为 `0.146195`，新 2-vacuum×3-static full finite-`Nt` point 为 `0.150716`，exact toy force `0.150000`。candidate local Jacobian **67/67 full-rank**、condition number `6.48e4`、reduced GLS objective `6.125`，3/3 起点均 full-rank，但最终 objective 横跨 `692.081…729.520`，说明至少有一支收敛到较差 basin。新模型的 force error 是 `7.16e-4` lattice units。无噪声 forward identity 的最大 component 差 `1.11e-16`；4 个聚焦测试覆盖公式 identity、参数维度/finite、能级顺序负控和主力梯度坐标。报告保留原始 NPZ、manifest、三组起点 receipt、fit 参数、图、源码与 hash；artifact **21/21**、source **11/11** 匹配。

该 pilot 只表明同一 finite-`Nt` 公式下 3 静态态 fit 可运行并在一个 toy panel 局部满秩，不证明全局可识别、multi-start basin 搜索充分、有限样本覆盖或物理 model-truncation bound。inverse-Jacobian SE 未校准，candidate 没有接入 force summary reader。下一步在扩充种子前先做受控的初始化/近简并/弱 ground-overlap profile 负控，量化 rank、condition、truth bias 和每个 basin 的目标差；只有这些通过预设 screen 才跑多 strata sampling/calibration。Wilson 生产 exporter/action convention、thermal/mixed q/h/x、正 force reference、独立 truncation bound 与授权/review 仍未有；C/F=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 三静态态有限-$N_t$ 候选：近简并/弱 overlap/模型错设初始化屏查

在单 panel estimator-matched pilot 后，按其下一步只做五个 deterministic synthetic negative-control profiles，不估 coverage：baseline、`E1-E0=0.035` near-degenerate、全部 ground-transition overlap 缩至 `0.05`、单真空态 truth/双真空态 fit、以及 `rho=0.75` + 时间异方差。每格 96 blocks、relative noise `0.003`、seed `2026114200+i`，均按 67 参数 full finite-`N_t` 2-vacuum×3-static candidate，保留三个初始化、raw matrix、fit receipt 与失败分母。

五格均得到 67/67 local Jacobian rank，planned/valid/failed/abstained=`5/5/0/0`，但局部满秩不保证 estimand 稳健。near-degenerate condition number 为 `1.185e6`，是五格最大；遗漏真空格为 `9.672e5`。关键负控是 weak-ground-overlap：它仍 67/67 满秩，force point 却为 `0.157576`，对 toy truth `0.150000` 的绝对偏移 `0.007576`（约真力 5.1%）。baseline error `0.000766`、near-degenerate `0.000480`、omitted-vacuum `0.000553`、dependent/unequal-variance `0.000151`；这些只是每格**单个** panel 的点误差，绝非 coverage、偏差上界或族群率。三起点在每格都收敛，但 objective/landscape receipt 仍随 stratum 变；weak-overlap 例子已经否定“full-rank 就可按小 delta SE 认证”。图左显示各格点与 exact force，灰竖线连接点误差；右图用 log 轴显示 Jacobian conditioning。数据包有五份 raw NPZ、manifest、逐格 fit/start JSON、图、协议与恢复记录；artifact **34/34**、source **12/12** 匹配。聚焦测试 **3 passed**；全仓 CPU suite **574 passed in 78.07 s**。

报告 README 首次渲染曾因字典 literal 大括号未 escape 而中止；五格 fit、CSV、raw matrices、fit receipts 和图当时均已写完。本次按 `--finalize-existing` 从原有 receipts 修复 README 与 hash，更新 report-only source snapshot，**没有重跑、删除或替换任何 panel**；报告明确记录了这一恢复。方法上该 screen 让 3-state candidate 进入 **NO-GO as a force bound**：弱 overlap 反例已超过 1% model-truncation budget 一个数量级左右，即使 local rank 满。之后若继续只做一个明确的研究目的——对弱 overlap 下 ground-state energy/force 的识别性做 constrained profile / overlap floor 扫描，并把“缺独立 overlap 下界”时的输出设计为 abstain；不要用新 seed 频率把单个反例变成 coverage 结论。真实 overlap/gap receipt、production `C_ij`/source-action convention、thermal/mixed q/h/x、positive force reference、预算、授权及 independent review 仍缺；Wilson 两 lane=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed data closed。

### 2026-11-28 弱 ground-overlap 下界条件 profile：局部近似弃权屏查

按上一节提出的 `A_ground` floor 方向，在不引入新样本的前提下复用弱-overlap stratum 的同一 raw panel（原始矩阵 SHA-256 `ba7ec51a…582921`）与已保存 67 参数 fit。这里的 toy overlap 定义为 `min_R |A[m=0,n=0,operator=0]|`，处于 endpoint toy normalization；`0.045` 与 `0.075` 只是敏感度情景，不是物理先验或独立测量下界。先计算 whitened residual 的中心差分 Jacobian，再在 `F_abs=E0(R=3)-E0(R=2)` 网格上解有 overlap 不等式约束的 local Gauss-Newton KKT profile；检查条件包括非线性 objective mismatch ≤10%、精确 force 偏差 ≤`0.0025` lattice units、最大参数位移 ≤`0.25`。

18 个规划 profile 点中仅 **2/18** 通过局部性检查：无 floor 与 `A_ground>=0.045` 各自都只有原 fit center `F=0.1575756` 通过（各 1/6）；`0.075` 情景为 **0/6**。其余 **16** 点因为线性化误差或参数位移过大被显式记为 `ABSTAIN_LOCAL_LINEARIZATION_BREAKDOWN`；故三个 floor 情景全部因 profile grid 不完整而不给局部区间。最近的非中心点 `F=0.16` 已有约 `0.548` objective mismatch fraction；`0.075` 情景最大参数位移约 `9.87`，明显超出局部展开的信任范围。即使单个中心点有效，也不能构成区间。缺独立 open-calibration overlap-floor receipt 时 gate 输出 `ABSTAIN_NO_INDEPENDENT_OVERLAP_FLOOR`。

[图文报告与 profile 曲线](f_lane_three_static_overlap_profile_20261128_v1/README.md)：左图分别显示无 floor / `0.045` 的局部 objective 曲线，右图用独立纵轴显示 `0.075`；叉号表示未通过局部 fidelity 检查。报告保存原输入 panel、来源 manifest/fit receipt、18 行逐点 profile、协方差诊断、协议、代码快照；artifact hashes **18/18**、source snapshots **7/7** 匹配。新增 fail-closed/local-KKT focused tests **2 passed**；全仓 CPU suite **576 passed in 78.85 s**。

**裁决与后续：**该低成本线性化方法是 **NO-GO as a force interval**；不能把 nominal `Δobjective=3.84` 当 95% 区间，也不能使用 hypothetical floor 认证物理力。下一条 CPU 路线若继续，应先为有限-$N_t$ 2-vacuum×3-static 模型实现并有限差分核验解析 residual Jacobian，再以非线性 full nuisance refit 做小型 conditional force-profile；每个网格仍须保留收敛失败和局部/全局解诊断。如果全 refit 对弱 overlap 仍无法稳定或 profile 只在假设 floor 下闭合，停止方法扫描并等待独立 production overlap receipt。任何情形下缺 production `C_ij`/action convention、独立 overlap/gap/thermal/mixed bounds、正力 reference、review 与 open-calibration 授权均继续 abstain；双 lane `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 exact finite-$N_t$ 非线性 overlap-floor profile pilot

为落实上节后续，在新文件 `f_lane_three_static_nonlinear_overlap_profile.py` 中实现 2-vacuum×3-static 67 参数 forward model 的解析 whitened residual Jacobian，并在每个目标 `F_abs=E0(R=3)-E0(R=2)` 下消去 `R=3` ground-energy logit，精确固定力；nuisance spectrum / overlap 用有界非线性 GLS full refit。每个 force/floor cell 保留 captured-fit start 与降低 excited-vacuum overlap 的第二 start。analytic Jacobian 对全部 67 个 raw model 参数的 central finite-difference 最大绝对与缩放差均为 `8.82e-12`；精确 force elimination 的链式导数也有单测核验。

仍只复用前述同一弱-overlap synthetic panel，故是条件方法 pilot 而不是独立覆盖率实验。18/18 cell 均有效、36/36 starts 均有效，所有 profile Jacobian 66/66 满秩；condition number 中位数 `9.70e4`、最大 `5.83e5`，每 cell 两个起点的最佳目标差最大 `0.00359`。在无 floor 与 toy floor `0.045` 下，名义 `Δobjective<=3.84` 的粗网格集均为 `[0.157576,0.160]`，没有包含本 toy 的 exact truth `0.150000`；在 `0.075` 假设下最佳点落在 `0.18` 网格端点，必须标记 clipped。该单面板结果不能声称 undercoverage rate，也不能把 floor 当外部证据；absence-of-independent-floor gate 仍为 `ABSTAIN_NO_INDEPENDENT_OVERLAP_FLOOR`。

[非线性 profile 图文包](f_lane_three_static_nonlinear_overlap_profile_20261128_v1/README.md)保存逐 cell 两起点拟合坐标、objective/rank/condition/nfev、输入 panel、来源 receipts、Jacobian check、图及代码快照；artifact hashes **19/19**、source snapshots **7/7** 匹配。新增解析 Jacobian 与 force-elimination 测试 **2 passed**；全仓 CPU suite **578 passed in 76.96 s**。

**当前结论：**精确非线性 profile 在同模型同 panel 上比 Gauss-Newton 局部 approximation 稳定，但单 panel 粗网格的 nominal set 仍排除 truth，`0.075` floor 下还受边界裁切影响；因此仍 **NO-GO as a calibrated force interval**。下一个 CPU 工作可固定生成过程与 profile 阈值，用新 seed 做小规模 weak-overlap panel calibration（逐 panel 保存 truth containment、有效/失败/弃权分母、每个 profile 的两起点与边界裁切），并另做 analytic Jacobian 的随机参数负控；先看是否能复现单 panel 的 truth-exclusion。即便 toy coverage 较好，也不能关闭 production overlap-floor、finite-sample calibration、reference、independent review 或资源授权门。

### 2026-11-28 weak-overlap exact nonlinear profile：六 panel 条件覆盖屏查

按上一节计划固定模型和规则，以 6 个新 RNG seed `2026114300…4305` 生成同一 weak-ground-overlap DGP（96 ordered blocks、AR(1) `rho=0.5`、relative noise `0.003`、exact force `0.15`），逐 panel 执行 2-vacuum×3-static fit，再对无 overlap floor 与 toy oracle floor `0.045` 各做 exact-force nonlinear nuisance profile。每 panel 的 grid 为固定 `{0.14,0.15,0.16,0.17,0.18}` 加该 panel 的 fitted center；nominal profile set 取 `Δobjective<=3.84` 的 accepted grid hull，边界裁切单独标记。`0.045` 恰是这组生成 truth 的 `min_R |A[m=0,n=0,operator=0]|`，仅作已知 toy truth 的 oracle 条件，不是生产可用独立界。

结果：candidate fit **6/6** 有效；profile cells **72/72**、两起点 **144/144** 有效/满秩，失败/弃权 `0/0`；局部 condition number 中位数 `3.24e4`、最大 `1.09e5`，两起点 objective 差的中位数 `3.49e-7`、最大 `3.92e-5`。candidate point force 跨 `0.141366…0.151985`，体现同一弱 overlap DGP 的有限样本波动。

以**未裁切完整 profile set**为覆盖分母：无 floor 观察到 **2/5** containment，另 1/6 panel 的 set 在 grid 边界裁切；Wilson 95% binomial interval `[0.118,0.769]`。oracle floor `0.045` 为 **3/6**，Wilson 95% interval `[0.188,0.812]`，无边界裁切。故 6 个 toy replicates 中任一做法都没有接近名义 95% containment；但 MC interval 很宽，不能由此估计通用 coverage，也不能据此诊断真实生产 coverage。图里蓝色横线包含 `0.15`，红色不含，向右三角表示 grid clip；逐 panel objective/profile/fit receipts 可重算这些分母。

[六 panel profile 图文报告](f_lane_three_static_overlap_profile_calibration_20261128_v1/README.md)留有逐 panel raw matrices、manifest、point fits、每个网格的两份起点参数、interval 规则、图及源码快照；artifact hashes **45/45**、source snapshots **7/7** 匹配。校准分母与 binomial 区间 helper tests **4 passed**；全仓 CPU suite 结果见同日跨任务回归记录。

**裁决：**exact-force nonlinear profile 方法可执行，但 `Δobjective<=3.84` 在这个小型弱-overlap synthetic DGP 屏查中表现为远低于名义值的 containment，不能作 95% 力区间；oracle floor 也没有救回该结果。下一步先做随机参数点 analytic Jacobian 负控、增加 panel 数并至少加入 near-degenerate / omitted-vacuum / dependent-heteroscedastic strata，以得到可用的 simulation coverage / abstain map；正式使用前仍需独立 production overlap-floor receipt、open-calibration 数据、force reference 与审阅。缺这些 receipt 仍输出 `ABSTAIN_NO_INDEPENDENT_OVERLAP_FLOOR`，Wilson 双 lane=`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 exact nonlinear force profile：多 strata 小样本 abstention map

按上一节计划，用 6 个 hash-verified weak-overlap panel 作为既有参照，并新增 baseline、near-degenerate、omitted-vacuum truth、dependent/unequal-variance 四组，各 3 个确定性 seed（`2026114400 + 100*stratum_index + replicate`）。每 panel 使用 generator 给出的 oracle ground-overlap floor 和无 floor 两种条件；各 profile cell 保留精确 force elimination、两个 starts、固定力网格加 point estimate、nominal `Δobjective<=3.84` 集与完整失败收据。三个 panel/stratum 只够定位数值脆弱区，不能估计通用 coverage。

![多 strata、两种 overlap-floor 条件下的 conditional force profiles](f_lane_three_static_stratified_profile_20261128_v1/stratified_profile_intervals.png)

总面板 **18/18** point fit 有效，其中 weak-overlap 6 个来自前一份 hash-verified 报告、其余 12 个是新面板。profile cells **195/216** 有效、失败/弃权 **21**；start fits **380/432** 有效、失败/弃权 **52**。无 floor / oracle floor 的未裁切区间与 toy truth 命中数分别为：weak-overlap **2/5**、**3/6**；baseline **1/2**、**1/2**；near-degenerate **0/1**、**无完整区间（0/3 panels）**；omitted-vacuum **1/2**、**无完整区间（0/3）**；dependent/unequal-variance **0/2**、**0/2**。其中 `n` 是未裁切且完整的 panel 区间数，不是计划面板数；例如 near-degenerate no-floor 的两个 panel profile 不完整，只剩 1 个可计数区间。相应 Wilson 95% binomial intervals 在 summary 中逐格提供；可计数分母最大仅 6，且这些是受控 toy panel，不能解释成 production coverage。

关键诊断不是把“no interval”记为 miss：near-degenerate 的 oracle-floor profiles **0/3** 完整，omitted-vacuum 的 oracle-floor profiles亦 **0/3** 完整；两者在该设定下触发 optimizer/identifiability abstention。全体无效起点中，`max_nfev=1600` 被耗尽占 **49/52**，另 **3/52** 虽以 `ftol` 终止但未过 rank/约束有效性检查。baseline no-floor 有 **1/3** 面板 profile 不完整；dependent/unequal-variance 两种 floor 各有 **1/3** 不完整。profile grid 未作连续插值，`3.84` threshold 和 grid 均未经 coverage 校准。

[完整图文报告与逐格数据](f_lane_three_static_stratified_profile_20261128_v1/README.md)保留了每 panel 的 raw matrix、manifest、point-fit / profile receipts、protocol、summary、图和源码快照；artifact hashes **75/75**、source hashes **8/8** 已逐项复核。新 Jacobian randomized perturbation regression 与 stratified helper tests 共 **8 passed**；全仓 CPU suite 结果将在下方跨任务回归记录中更新。整个屏幕只用公开的 synthetic toy generator 与先前 open 式合成报告；生产 Wilson、sealed inputs、GPU/QUDA 均未读取或执行。

**方法结论与下一步：**固定 `Δobjective=3.84` 的 profile 在 weak-overlap 小屏中已显示低命中；本次进一步表明 oracle floor 并不能自动使困难 strata 可评估，且 near-degenerate / omitted-vacuum 的高 floor 条件会使 profile 大量弃权。不得把被弃权 panel 从计划面板中静默删去后再称覆盖率；至少同时报告 nominal interval containment、完整率、裁切率和优化失败率。下一条纯 CPU 工作应先做 profile solver 改进实验：检查失败起点的 basin/objective、参数缩放与 Jacobian 条件数；试验在每个 force target 之间 warm-start/continuation，并对 floor-active 约束加可行初值，完整保存旧算法为对照。预先比较完整率、有效率、truth containment、区间宽度和每个 cell 的 `nfev`；不能只优化 coverage、不能把 warm-start path 当独立 starts。若同预算下困难 strata 仍不能给完整 profile，应把报告范围定为**条件估计器的弃权图**并停止 seed 扩增，转向可识别性/estimand 重定义。无论 solver 改善如何，独立 production overlap-floor receipt、校准的 profile threshold、正力 reference、物理 source/operator convention、independent review 与 open-calibration 授权仍未齐；物理门继续 `ABSTAIN_NO_INDEPENDENT_OVERLAP_FLOOR`，C/F=`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 失败 profile cell 的邻点 continuation 起点重试

为检验上节所列 solver 改进，仅重跑 stratified report 中 near-degenerate 与 omitted-vacuum 两组、toy oracle floor `0.9` 下 **13 个 cold-invalid cells**；不新增 seeds 或重跑原来有效格点。每次保留 point-fit start，并把同 panel / 同 floor 中最近力点的 cold-valid 参数作为第二个 `neighbor_force_continuation` start；相邻参数在新 target force 下重新施加精确力约束。并列距离按较低 target force、再按 objective 确定。每 start 仍限 `max_nfev=1600`。

![按同一 panel 相邻已收敛力点作第二起点后的格点状态](f_lane_three_static_profile_continuation_20261128_v1/continuation_cell_status.png)

继续起点救回 **3/13** 个 cell，全部来自 near-degenerate；总 continuation starts **3/26** 有效，失败/弃权 **23/26**。near-degenerate oracle-floor profile 完整率由 cold **0/3** 增至 **1/3**，唯一完整 interval 仍 **不包含** toy truth（0/1，Wilson 95% `[0,0.793]`）；omitted-vacuum 保持 **0/3** 完整、没有可计 containment 分母。三个救回 cell 的总 `nfev` 为 **2054、1930、1817**；各自已有 point-fit 起点与 continuation 起点，不能把它们解释成独立样本或独立 multistarts。该小型重试说明邻点 warm start 可减少少数近简并格点的弃权，但没有修复遗漏真空组，也没有给出包含真值的完整 interval；不支持增加预算或继续 seed 扩样。

只读归因保存的 attempt receipts：原 cold-invalid cells 中 **26/26** 个失败 starts 都耗尽 `max_nfev=1600`，且都保留 Jacobian rank **66/66**；其 condition number median / max 为 `6.43e6 / 1.10e10`。邻点重试失败的 **23/23** starts 同样达到评估上限且 rank **66/66**，condition median / max 为 `1.76e6 / 1.10e10`。两组的 ground-overlap floor slack 最小值均为 0，说明至少有拟合贴在 toy floor 上。**观测**指向优化收敛/病态困难，而不是这些终点的局部 rank loss；它不证明全局可识别性，也不证明这些 profile cells 不可行。失败分解和数值表已写入报告 README / protocol，没增加重拟合。

[重试报告、配对表和逐 cell receipts](f_lane_three_static_profile_continuation_20261128_v1/README.md)：输入 panel 文件均由上一 stratified report 的 artifact hashes 核验并捕获 immutable bytes；本次报告 artifact hashes **15/15**、source snapshots **9/9** 已复核（执行后导入闭包审计补入了三个未改变的运行依赖源码，并在 protocol 中记录）。定向 continuation/profile tests **12 passed in 1.14 s**；PR #6 全仓 CPU suite **588 passed in 78.37 s**。未使用 production Wilson、sealed inputs、GPU 或 QUDA。

**下一步：**不再对相同 cell 增加起点或提高 `nfev`。先按失败格点输出残差、active overlap bound、Jacobian singular vectors/condition、两起点 objective 与收敛状态，区分不可行/近简并/仅优化慢；只在 source 参数尺度和 floor 参数化有可检验改进后做一次固定 panel 的 paired solver comparison。若同预算的 profile completion 仍不足，就把该 estimator 限定为 abstain-map 诊断并转向重新定义可识别 estimand。生产 overlap-floor、物理 source/operator 约定、force reference、独立 coverage/contamination review 和 open-calibration 授权仍未齐；物理 gate 继续 abstain，Wilson 两 lane=`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 保存终点 stationarity 与 TRF/dogbox 配对屏查

先对 continuation report 中失败的保存终点做只读复算，再在相同六份 synthetic panel 和固定力网格上比较另一种有界求解器。复算前，stratified profile 与 continuation 两份输入报告分别完整通过 artifact hash **75/75**、**15/15**；每个终点重建的 whitened objective 与 Jacobian condition 均与原 receipt 数值吻合。分析没有重新调用 optimizer。

只读 gradient 使用 `J.T @ residual`，对距有限 bounds 相对容差 `1e-7` 内且梯度指向可行域外的分量作投影，再除以 whitened Jacobian 的列范数。该量近似 `x_scale='jac'` 下的 box-constrained scaled first-order optimality，不是原 SciPy receipt 中保存的 `optimality` 字段。cold failures **26/26** 与 neighbor retry failures **23/23** 都在 `nfev=1600` 停止且局部 rank 为 **66/66**；投影梯度中位数 / P90 / max 分别为 **0.339 / 4.91 / 10.3** 和 **0.115 / 1.64 / 10.3**，全部显著高于配置 `gtol=1e-9` 的量级。故这些端点仍有可见下降方向，支持“预算耗尽/病态收敛”的解释；不能推成 profile 不可行或全局不可识别。列单位归一化 Jacobian 的最弱局部方向，平均平方载荷在 R2 amplitudes 上为 cold **0.482**、neighbor **0.573**；这是端点局部、参数化相关的提示，不是全局 identifiability 结论。

随后固定数据、协方差、目标、解析 Jacobian、bounds、起点与 `max_nfev=1600`，仅将 `trf` 换成 `dogbox`。总计重跑 **39 个去重 start/force jobs**，与冷启动和邻点分支形成 **52 行配对比较**。两分支各有 dogbox **13/26** starts 通过原 valid 条件；其余 **13/26** 均达到评估上限。cold starts 的 TRF→dogbox valid starts 为 **0/26→13/26**，neighbor starts 为 **3/26→13/26**。按 force cell 看，dogbox 在 cold 分支 **7/13**、neighbor 分支 **7/13** 恢复，分别高于 TRF 的 **0/13** 和 **3/13**；dogbox 的 nfev median/max 两分支均为 **1423/1600**。

但决策相关结果没有改善：两种 dogbox 起点分支都只有 near-degenerate **1/3** profile 完整，omitted-vacuum 仍 **0/3**；唯一完整、未裁切区间仍未包含该 panel toy truth（**0/1**）。相较 neighbor-TRF，dogbox 额外救回的局部 cells 没有闭合任何新 panel。因此**本屏只支持“dogbox 可减少单 cell 数值弃权”，不支持把 profile 变成可用力区间**。停止在这六个复用 panel 上继续堆 solver、起点或 `nfev` 变体，不再用这些 seed 选择/调参后宣称覆盖。

图文与审计文件：[保存终点 stationarity 报告](f_lane_three_static_profile_stationarity_20261128_v1/README.md)和[TRF/dogbox 配对报告](f_lane_three_static_profile_dogbox_20261128_v1/README.md)。前者 source snapshots **8/8**、artifact hashes **13/13**；后者 source snapshots **8/8**、artifact hashes **13/13**；完整输入 manifest 均复核通过。改动后全仓 CPU suite **588 passed in 80.02 s**；两个新增诊断模块 `py_compile` 成功，`git diff --check` 通过。全部结果仍限 synthetic CPU，没读生产 `C_ij`、GEVP、sealed split，也没运行 GPU/QUDA。

**本支线的下一步停止规则：**不再对当前 `Δobjective<=3.84` profile 作同样 seed 的局部数值调参。若重开 profile 研究，先提出改变模型/参数化或 estimand 的可证伪方案，并在看新 panel 前冻结目标指标、solvers、起点和接受门槛；报告所有 fit/cell/panel 的有效、失败、弃权与裁切分母，不把拟合可完成等同覆盖校准。若没有生产独立 overlap-floor receipt 与 open calibration 样本，仍 abstain。真实 Wilson C/F 的 source/operator/time conventions、matched `N_t=32` thermal/mixed 污染界、正 force reference、模型截断/误差预算、独立审阅和授权都未由本次 synthetic 对照补上；C finite-T Creutz 与 F ground-state force 继续分轨，双 lane `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 最大分量相位图的正谱参数化检查

当前 [`f_lane_three_static_two_vacuum_candidate.py`](f_lane_three_static_two_vacuum_candidate.py) 对每个 `(R,m,n)` overlap vector 都把 operator 0 固定为正实相位锚。这个 chart 对一般非零向量完全够用，但 `two_state._pack_amplitude` 会拒绝 `Z_0=0` 的向量，即使 `Z_1` 或 `Z_2` 非零、完整 `3×3` 正谱外积矩阵仍能包含该态。新增独立原型 [`f_lane_three_static_pivot_chart.py`](f_lane_three_static_pivot_chart.py)：逐 transition 选 `argmax_i |Z_i|` 为 pivot，消去共同相位后将正的最大分量存为 log-amplitude，其余两个复分量直接存储；参数数目仍为 67，有限-$N_t$ trace 与当前 candidate 的物理模型不变。全零向量没有可识别相位锚，明确拒绝。

文字流程：`positive finite-Nt spectrum -> per-(R,m,n) largest-|Z_i| pivot -> phase rotation -> 67-coordinate encoding -> unchanged 2-vacuum × 3-static forward trace/Jacobian -> exact reconstruction and finite-difference checks -> diagnostic only`。

确定性 67 参数夹具实际用到三个 pivot，计数 `10/1/1`；重编码前后的模型向量最大差为 `1.11e-16`。解析 Jacobian 与中心差分的最大绝对 / 单位缩放差为 `5.03e-11`。单独的 `Z=(0,0.70+0.10i,-0.20+0.10i)` fixture 由新 chart 精确表达，而现有 operator-0 packer 按预期拒绝；全零向量也按预期拒绝。新增 [`test_wilson_f_lane_three_static_pivot_chart.py`](../../tests/test_wilson_f_lane_three_static_pivot_chart.py) **5 passed**；与 Optimize cost-ledger 数值边界的两组定向测试合计 **11 passed**。README 用文字流程记录结果；`artifact_hashes.json` 的 **2/2** 与 `source_hashes.json` 的 **4/4** 均按 SHA-256 复核匹配。

这关闭的是参数表示对“第 0 算符分量恰为零”的软件盲点，不代表 profile optimizer 的完成率、覆盖率或物理污染界有所改善。后续的 hash-verified point-fit screen 已于本文件末节完成；其冻结推进门限判定不进入 paired profile。没有独立 overlap-floor、正力 reference、source/operator/time convention、thermal/mixed/truncation receipts 和 reviewer 前，两条 Wilson lane 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-11-28 全仓 CPU 回归：pivot chart 与成本边界修正后

该历史快照的 PR #6 checkout 全仓 `python -m pytest -q tests` 为 **599 passed in 83.58 s**。当时纳入 Wilson pivot-chart 5 项与 Optimize cost-ledger overflow 2 项测试；同一测试文件集中的 4 项 cost-ledger 基础测试也首次进入那次全仓复跑。Wilson pivot chart 的 model/Jacobian 摘要、4/4 source hashes、2/2 artifact hashes 另见 [`f_lane_three_static_pivot_chart_20261128_v1/README.md`](f_lane_three_static_pivot_chart_20261128_v1/README.md)。该次 `py_compile` 与 `git diff --check` 通过；当时后续 suite 为 600。精确零分量扩展后的最新 suite 为 603，见本文末节。

文字流程：`Wilson exact chart round-trip + zero-anchor support + Jacobian regression / Optimize finite-cost overflow negatives -> full CPU suite -> 599 passed -> source and artifact digests checked`。这只验证 CPU 软件路径与上述确定性夹具；没有读取 production/sealed measurements、没有运行 GPU/QUDA，也没有形成 Wilson force coverage、Optimize paired risk/cost、Pion anchor bridge 或 physical score。C finite-T Creutz、F ground-state force、Optimize 与 Pion 均维持既定 `NOT_READY/UNCERTIFIED` / `physical_score=null` 边界。

### 2026-11-28 最大分量 chart 的配对点拟合 screen：profile 门限未通过

先按 v1 固定协议尝试 12 panels × 3 starts × 2 charts，共 72 个有限差分拟合。进程运行约 23 分钟仍在第一个 fit，尚无任何完整结果；停止原因是计算代价，与拟合优劣无关，见 [`v1 execution status`](f_lane_pivot_chart_fit_comparison_20261128_v1/execution_status.json)。0 项拟合完成、无失败/弃权结果，部分进度未当作证据。为保持比较的物理统计条件，v2 只把两 chart 的数值差分 Jacobian 改为已有解析 Jacobian；panel、starts、objective、TRF、`x_scale='jac'`、`max_nfev=8000`、容差、rank-67 validity 和推进门限都保持一致。fixed operator-0 chart 等价于 largest-pivot map 所有 pivot index 为 0；解析 Jacobian 与中心差分以及同一 model 的数值等价关系已有回归验证。

v2 的[图文报告](f_lane_pivot_chart_fit_comparison_20261128_v2/README.md)记录完整 planned denominator、每个起点的 solver calls、时间、rank、condition number、objective、force 与失败原因。结果为：panel initializer `12/12/0/0`，source capture `36/36/0/0`，fixed operator-0 `36/36/0/0`，largest-component pivot `36/32/4/0`（均为 planned/valid/failed/abstained）。分层 fixed / pivot 有效率分别是 baseline `9/9` 对 `9/9`、near-degenerate `9/9` 对 `9/9`、omitted-vacuum truth `9/9` 对 `6/9`、dependent/unequal-variance `9/9` 对 `8/9`。pivot 没有救回 fixed chart 的失效起点。32 个双方有效起点上的中位 `nfev+njev` 节省比例为 baseline `-456.0%`、near-degenerate `+32.5%`、omitted-vacuum `-136.7%`、dependent/unequal-variance `+21.5%`；负值代表 pivot 更慢。虽两个 strata 达到了 20% 节省条件，但 pivot 在另两个 strata 丢失有效起点，故预设的 profile gate 为 **不推进**。pivot 四个失败都达到 `nfev=8000` 上限、局部 Jacobian rank 仍为 `67/67`，condition number 约 `1.95e8–6.37e8`。这支持“当前坐标下迭代/条件数困难”的解释，不证明相位表示能力缺失。各 panel 两 chart 的 best-force 差异最大绝对值 `1.76e-5` lattice units，但仅是复用 synthetic data 上的点估计。

![固定 operator-0 与 largest-component pivot 的配对拟合诊断](f_lane_pivot_chart_fit_comparison_20261128_v2/fit_comparison.png)

文字流程：`12 个 open synthetic panels -> same covariance / initializer / 3 starts -> 两个 phase charts 与共同解析 Jacobian -> 每起点保留 status/calls/rank/condition/force -> 检查分层有效数与中位 evaluation savings -> 预设门限失败，停止 profile 比较`。v2 的 artifacts **9/9** 与 source snapshots **7/7** 匹配。新增解析 Jacobian 等价回归后，PR #6 全仓 CPU suite **600 passed in 89.08 s**，定向 chart tests **6 passed in 1.08 s**，`py_compile` 与 `git diff --check` 通过。此前 599 的结果作为历史快照保留；最新为 600。

该 screen 是 point-fit feasibility 诊断，不估计 profile coverage、q/h/x 污染或物理力。不要在这组重复 panels 上继续 profile / seed / solver 扫描。若继续 CPU 方法研究，先冻结新的独立 exact-`Z_0=0` synthetic DGP、noise/covariance、initialization、bounds 与残差目标，再比较固定 chart 的贴边/表示残差和 pivot chart 的完整拟合分母；这用于检验该 chart 的目标用例，不得把现有 12 panels 改称确认样本。C finite-$T$ Creutz 与 F ground-state force 仍分轨，Wilson 为 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

## Exact-zero overlap chart stress across three noise levels (2026-11-28)

The proposed exact-zero synthetic DGP has now been screened at three matrix-noise levels. At the target transition, the injected truth is exactly `Z_0=0` while operators 1 and 2 are nonzero; therefore the fixed operator-0 chart can only approach zero at its configured finite-coordinate floor `exp(-12)=6.1442e-6`, while the largest-component chart can encode zero exactly. For each of three seeds, one standardized Hermitian AR(1) noise realization is scaled across relative noise `{0.0003, 0.003, 0.01}`; each of the 9 panels has 96 blocks, `rho=0.5`, three paired oracle-derived starts, panel-specific regularized covariance, analytic Jacobians, TRF, and `max_nfev=2000`. This remains an optimizer feasibility screen with oracle starts, not a production-initializer test or coverage study.

![Exact-zero overlap chart behavior across noise levels](f_lane_pivot_chart_exact_zero_20261128_v2/multi_noise_comparison.png)

The figure reads left to right: fit completion fraction per noise level; fitted `|Z_0|` at the exact-zero transition, with the fixed-chart lower bound; and absolute point-force error against the toy truth `0.15` lattice units. Its force-error whiskers are standard deviations of the three seed-level mean errors, not uncertainty intervals. The target-zero panel demonstrates a useful split: fitting exactly at zero is a representational property, while recovering zero from noisy correlators is an inference problem.

| Relative matrix noise | Fixed chart valid / planned | Largest-pivot valid / planned | Median fitted `|Z_0|`, fixed / pivot | Median absolute force error, fixed / pivot (lattice units) | Median solver evaluations, fixed / pivot |
|---:|---:|---:|---:|---:|---:|
| 0.0003 | 5/9 | 9/9 | `6.1453e-6` / `1.0875e-3` | `6.4143e-5` / `6.4132e-5` | 1243 / 95 |
| 0.003 | 8/9 | 8/9 | `6.1560e-6` / `1.1658e-2` | `6.4221e-4` / `6.4214e-4` | 576 / 543 |
| 0.01 | 8/9 | 7/9 | `6.2326e-6` / `3.8673e-2` | `3.1463e-3` / `3.1463e-3` | 280.5 / 304 |

Across all 27 paired starts, fixed operator-0 was valid **21/27**, largest-pivot **24/27**, and both charts were valid **18/27**. Pivot rescued 6 fixed-chart failures but lost 3 fixed-valid starts; neither representation dominates on completion. All 9 nonvalid fits reached `max_nfev=2000` with local Jacobian rank 67/67; their reported condition numbers range from approximately `3.29e5` to `1.45e8`. Thus the observed failures are consistent with difficult local convergence/conditioning in these fits, not demonstrated local rank loss; this does not establish global identifiability. At the lowest noise the fixed chart piles up at its imposed floor, while the pivot estimates move away from zero as noise grows. Because there are only three seeds per noise level and the starts use oracle truth, neither this pattern nor the near-identical force errors supports a population ranking, a zero-overlap confidence statement, or profile coverage.

Evidence and reproduction: the [single-panel report](f_lane_pivot_chart_exact_zero_20261128_v1/README.md) has artifact/source hashes **13/13** and **10/10**; the [three-noise report](f_lane_pivot_chart_exact_zero_20261128_v2/README.md) has **37/37** and **11/11** matching hashes. Its `fit_results.csv` retains every planned fit, status, solver count, rank, condition number, force and failure reason. The first multi-panel attempt validated all nine source snapshots but stopped before fitting because the driver lacked a `cholesky` import (**0/54 fits attempted**); its `ABORTED_BEFORE_FIRST_FIT` receipt is preserved under `f_lane_pivot_chart_exact_zero_20261128_v2_incomplete/`, and none of its state contributes to the numerical result. The corrected driver was then run into a separate no-clobber output directory. The focused exact-zero tests cover deterministic Hermitian generation, exact-zero encoding versus finite floor, and common-noise scaling across levels.

**Next CPU boundary:** stop extending the same oracle-seeded noise grid or relaxing `max_nfev`. A useful follow-up must change the initialization information: derive starts only from the synthetic matched-`N_t=32` correlators using the existing production-like initializer path, then compare fixed and pivot charts with a separately frozen overlap-initialization rule and keep all planned/valid/failed/abstained starts. If no stable initializer exists for an exact-zero component, retain abstention as a valid outcome rather than injecting oracle amplitudes. Only a later independent open-calibration sample with production conventions could address coverage or contamination. The current work does not read production/sealed Wilson data or run GPU/QUDA; C finite-`T` Creutz and F ground-state static force remain distinct, both lanes remain `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, and `physical_score=null`.

Full PR #6 CPU regression after this diagnostic is **603 passed in 82.18 s**; the exact-zero focused file is **3 passed in 0.93 s**. The startup-error receipt remains outside this test denominator because it documents a previous diagnostic execution, not an application test failure.

## Exact-zero phase charts with matched-`N_t=32` data-driven starts (2026-11-28)

To test the initializer gap left by the preceding oracle-start screen, I reused its same nine hash-bound panels and did not add seeds or change the DGP. For each panel and each `R`, the start is estimated only from that panel's `N_t=32`, `T=3…7`, three-operator `3×3` matrices: a three-static-state joint GLS fit to the 96 blocks. Those fitted static energies and overlaps initialize the same full finite-`N_t` two-vacuum × three-static-state force model. The three existing `(epsilon, excited-overlap scale)` starts are paired; the pivot chart is only a re-encoding of the same fixed-chart physical start. Exact toy truth is used after fitting to calculate point-force error, never to construct initial parameters.

![Data-driven matched-`N_t=32` initializer and phase-chart screen](f_lane_pivot_chart_exact_zero_nt32_initializer_20261128_v2/initializer_chart_comparison.png)

The diagram shows, left to right, valid full-fit fractions per noise level, the fitted `N_t=32` target `|Z_0|` versus the initializer and fixed-chart bounds, and absolute force-point error. Error bars show standard deviations of seed-level mean errors, not confidence intervals. Source capture was `27/27`; per-radius initializers were `18/18` valid and rank 18/18. Their local condition numbers ranged from about `2.52e3` to `6.01e9`, so “valid” does not imply numerically stable or unbiased ground-state estimates.

| Relative noise | Fixed valid / failed / abstained | Pivot valid / failed / abstained | Median initialized target `|Z_0|` | Median force error, fixed / pivot | Median solver calls (`nfev+njev`), fixed / pivot |
|---:|---:|---:|---:|---:|---:|
| 0.0003 | 4 / 2 / 3 | 8 / 1 / 0 | `2.829e-3` | `6.251e-5` / `6.413e-5` | 2046 / 117.5 |
| 0.003 | 5 / 4 / 0 | 6 / 3 / 0 | `3.571e-2` | `5.038e-4` / `7.760e-4` | 2263 / 208 |
| 0.01 | 6 / 3 / 0 | 6 / 3 / 0 | `1.050e-1` | `2.260e-3` / `2.198e-3` | 353 / 284.5 |

Overall fixed operator-0 was valid **15/27**, failed **9/27**, and abstained **3/27**; largest-pivot was valid **20/27**, failed **7/27**, and abstained **0/27**. Both were valid on **10/27** paired starts. The three fixed-chart abstentions all occur in the lowest-noise `seed=202611281128` panel. For the exact-zero target transition, its `N_t=32` initializer is pinned at `|Z_0|=1e-8`; the fixed full-fit chart requires `log|Z_0| >= -12` (`|Z_0| >= 6.144e-6`). Its three fixed start coordinates are `-18.421` for vacuum ground and `-20.030`, `-19.471`, `-19.114` for the scaled excited-vacuum copies, so all three are out of bounds before optimization. The pivot chart keeps the large operator-1/2 components as phase anchors and can encode these small operator-0 components as ordinary non-pivot coordinates.

All **16** full-fit optimizer failures reached `max_nfev=2000` and retained local Jacobian rank `67/67`; their reported condition numbers span roughly `5.52e5–6.45e9`. This points to convergence/conditioning difficulty for the saved starts, not local rank loss or a demonstrated global identifiability result. The pivot chart's completion advantage is clearest in the low-noise panel where the initializer floor conflicts with the fixed full-fit domain. At medium noise, pivot has one more valid start but a larger median force-point error; at high noise, both charts have the same valid count and similar force errors. Therefore this is evidence that the pivot chart prevents a specific bounds-related abstention and improves this small numerical completion screen, not evidence of better physical force estimation or profile coverage.

The [report and per-fit CSVs](f_lane_pivot_chart_exact_zero_nt32_initializer_20261128_v2/README.md) bind the reused panel artifact-manifest hash, preserve all initializers and fit attempts, and include a three-panel diagnostic plot. Output artifact and source hashes match **11/11** each. A first execution in `..._v1/` completed all fits but failed while serializing rows with optional status fields; its progress-only receipt and partial CSV are marked **not evidence**, and the corrected `..._v2/` run checkpoints complete result tables panel by panel. Focused initializer tests: **3 passed in 0.97 s**; full PR #6 CPU regression: **606 passed in 82.30 s**.

**Method decision:** keep the largest-component chart available for exact-zero/near-zero transitions. Do not claim a global ranking or spend more seeds on the same toy. A bounded next implementation test is a per-transition hybrid chart: retain operator-0 anchoring where the `N_t=32` fitted overlap is safely within the fixed chart bounds, switch only out-of-domain transitions to their largest-component pivot, then compare against both existing charts on these same paired panels. Its acceptance criterion should require no lower completion than pivot, exact model/Jacobian equivalence, preserved full denominator, and no promotion to coverage or physics claims. Production source conventions, independent calibration, profile coverage, q/h/x contamination bounds, reviewer and authorization remain open; Wilson C finite-`T` Creutz and F ground-state force remain distinct, both `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, no sealed data/GPU/QUDA.

## Matched-`N_t=32` per-transition hybrid chart: boundary case (2026-11-28)

To exercise the preceding implementation proposal, I used the already hash-bound low-noise panel `noise_0.0003_seed_202611281128`, whose fitted target `|Z_0|=1e-8` placed all three fixed-chart starts outside the full-fit bound. For each of the 12 `(R,m,n)` transition vectors, the new chart keeps operator 0 when `log|Z_0| >= -12`; only otherwise does it use `argmax_i |Z_i|`. The map is selected once from the matched-`N_t=32` initializer and held fixed during each optimizer call. Baseline fixed/global-pivot rows are read from the hash-verified preceding report; only the three hybrid fits were newly run, with the same panel, covariance, starts, full-fit model, bounds, TRF/Jacobian and rank rule.

![Per-transition hybrid chart boundary diagnostic](f_lane_pivot_chart_exact_zero_nt32_hybrid_20261128_v2/hybrid_chart_comparison.png)

文字流程：`hash-bound panel matrices -> per-R Nt=32 three-state initializer -> 12 transition-wise op0-domain checks -> 10 transitions keep op0, 2 switch to op2 -> exact-model re-encoding (max component difference 5.55e-17) -> fixed/global-pivot saved baselines plus three new hybrid fits -> planned/valid/failed/abstained chart table`。

| Chart | Planned | Valid | Failed | Abstained | Toy force errors by start (lattice units) |
|---|---:|---:|---:|---:|---|
| fixed op0 | 3 | 0 | 0 | 3 | not available; starts out of bounds |
| global largest pivot | 3 | 3 | 0 | 0 | `9.0642e-5`, `9.0643e-5`, `9.2561e-5` |
| per-transition hybrid | 3 | 2 | 1 | 0 | `9.2562e-5`, `9.0640e-5` (failed endpoint), `9.2561e-5` |

The middle hybrid start hit `max_nfev=2000` while retaining rank `67/67`; its finite endpoint is preserved and explicitly not counted valid. The two successful hybrid fits have condition numbers about `2.89e5`; global-pivot conditions span `6.27e5` to `1.16e10`. This is a one-panel coordinate-sensitivity observation, not an estimator or coverage advantage: hybrid recovers two of the three fixed-chart abstentions, but trails global pivot's `3/3` fit completion and leaves one difficult start at the evaluation cap. The point-error endpoints are similar. The graph separates completion statuses, shows the pivot selected for each transition, and plots all available force endpoints; the failed endpoint is called out in the report text and `paired_results.csv`.

The [hybrid report](f_lane_pivot_chart_exact_zero_nt32_hybrid_20261128_v2/README.md) includes the plot, transition map, all nine baseline/new fit rows, source capture and **12/12** artifact hashes; its 8/8 source-file hashes match, including the executed screen source. Two focused hybrid tests pass; the full PR #6 CPU suite is **608 passed in 83.47 s**. This reuses a development panel and does not establish independent replication, interval coverage, overlap-floor evidence, production convention validity, q/h/x or physical force bounds. No GPU/QUDA or sealed data was accessed; C finite-`T` Creutz and F ground-state force remain separate, `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.

**Next bounded test:** use a newly frozen open synthetic panel set rather than replaying these nine panels. Keep the chart rule, covariance policy, starts, optimizer budget and validity rule fixed before generating those panels. Compare fixed op0, global pivot and hybrid on identical per-panel blocks; include both a boundary stratum and a control stratum whose initialized `|Z_0|` is safely inside bounds. Report full planned/valid/failed/abstained denominators, failure-at-cap rates, condition numbers and paired force errors. Promote hybrid only if its completion is no worse than global pivot across the predeclared strata without worsening calibrated force performance; otherwise keep it as a bounds-rescue fallback. No such toy screen can close the remaining production, independence, contamination, reviewer, authorization or physical-certification gates.

## Fresh exact-zero truth versus safe-op0 control: initializer activation audit (2026-11-28)

To check whether the hybrid rule activates naturally under a zero-overlap truth, I froze a fresh paired synthetic screen before generation: three new seed IDs in each of two strata, relative matrix noise `0.003`, 96 ordered blocks, AR(1) `rho=0.5`, and the same finite-`N_t` 2-vacuum × 3-static model. Boundary truth sets only `Z_0(R=2,m=0,n=2)=0`; the control changes that truth component to `0.05`. Each panel independently feeds only its matched-`N_t=32` blocks to the existing per-R 3-state initializer; the exact truth is used after fitting only for force point error. All three charts then use identical starts, full-fit covariance, bounds, TRF settings, and the `67/67` local-rank validity rule.

![Fresh exact-zero truth and safe-control hybrid screen](f_lane_pivot_chart_nt32_hybrid_fresh_20261128_v1/hybrid_fresh_comparison.png)

文字流程：`predeclared zero-truth/control DGP + paired fresh seeds -> 6 hash-captured 96-block panels -> 12/12 matched-Nt32 per-R initializer fits -> check each target |Z0| against exp(-12) -> 54 paired fixed/global-pivot/hybrid full fits -> failure-count + force-error promotion gate`。

| Truth stratum | Chart | Valid / planned | Failed | Abstained | Median valid-fit force error (lattice units) |
|---|---|---:|---:|---:|---:|
| exact-zero boundary | fixed op0 | 6/9 | 3 | 0 | `2.3153e-4` |
| exact-zero boundary | global largest pivot | 6/9 | 3 | 0 | `2.0294e-4` |
| exact-zero boundary | per-transition hybrid | 6/9 | 3 | 0 | `2.3153e-4` |
| safe-op0 control | fixed op0 | 7/9 | 2 | 0 | `2.4697e-4` |
| safe-op0 control | global largest pivot | 5/9 | 4 | 0 | `2.4027e-4` |
| safe-op0 control | per-transition hybrid | 7/9 | 2 | 0 | `2.4697e-4` |

**Activation boundary:** all initializer fits were valid, but the exact-zero truth stratum returned initialized target `|Z_0|=0.01266–0.04076`, thousands of times above the fixed-fit floor `exp(-12)=6.144e-6`. The safe-control range was `0.05132–0.09489`. Across all six panels the hybrid selected **zero alternate pivots**, so every hybrid start was exactly the fixed-op0 parameterization. This report therefore distinguishes a zero *true overlap* from a boundary *fitted initializer coordinate*: the new seeds did not exercise hybrid rescue. The earlier one-panel reused boundary report remains the only actual out-of-domain rescue example.

The predeclared promotion gate **fails** because hybrid's median valid-fit force error is higher than global pivot in both truth strata (about 14% higher in boundary and 2.8% in control). Completion is equal to global pivot in the boundary stratum and higher in control, while max-evaluation failures are no more frequent. Across the 54 rows, fixed and hybrid each have `13/18` valid; global pivot has `11/18`. One fixed/hybrid boundary start stopped on `ftol` but had local rank `66/67`; all other failed rows reached the 2,000-evaluation cap with rank `67/67`. These three-seed summaries are exploratory toy point errors, not calibrated force uncertainty or estimator ranking.

The [report](f_lane_pivot_chart_nt32_hybrid_fresh_20261128_v1/README.md) contains the graph, transition/fit-level activation receipts, all 54 planned fit outcomes, six raw-panel packages, and hash manifests: artifacts **29/29** and source files **13/13** match. The two generator-contract tests pass; full PR #6 suite at that point was **610 passed in 86.07 s**. **Method decision:** do not promote hybrid as the primary chart, and do not spend further full-fit runs on those six panels solely to collect force errors. The requested lower-noise initializer-only follow-up is complete in the next section; its activation trigger is frequent enough in this toy to justify a separate conditional feasibility screen, also recorded there. These synthetic activation results cannot stand in for production overlap evidence, independent calibration, contamination bounds, or physical certification. No production/sealed data, GPU or QUDA was used; C finite-`T` Creutz and F ground-state static force remain separate, `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.

## Exact-zero initializer activation and conditional rescue follow-up (2026-11-28)

先前仅在三个 seed、单一噪声水平下观察到“零真值但 initializer 不贴边”，因此按既定 handoff 做了更低噪声的 initializer-only 检查。执行中 24 个 panel、48 个 per-R initializer fit 与 72 个 start rows 已完整落盘；首轮报告绘图因把不存在的 `target_operator0_abs` 当作 CSV 列名而终止。修正 CSV 字段读取与字符串数值转换后，直接复用保留行完成报告，**没有重跑 panel 或 initializer fit**。recover 记录、图、README 与 manifests 均写明这一过程。activation 报告为 artifact hashes **84/84**、source hashes **13/13**。

![Exact-zero initializer activation audit](f_lane_pivot_chart_nt32_hybrid_activation_20261128_v1/hybrid_activation.png)

文字流程：`24 个 exact-zero 配对噪声 panel -> hash capture 72/72 -> matched-Nt32 per-R initializer 48/48 -> fixed chart bound / hybrid trigger -> 三组起点越界统计 -> 汇总报告从保留 CSV 恢复`。

| 相对矩阵噪声 | panel | 有效 initializer | 达到 Nt32 overlap floor | floor-hit 的 Wilson 95% 区间 | fixed 越界起点 | hybrid 换 pivot 起点 | hybrid 越界起点 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.0003` | 12 | 12/12 | 5/12 | `[0.193, 0.680]` | 18/36 | 18/36 | 0/36 |
| `0.003` | 12 | 12/12 | 4/12 | `[0.138, 0.609]` | 12/36 | 12/36 | 0/36 |

模型坐标复编码的最大差为 `2.78e-17`。每组只有 12 个 panel，Wilson 区间很宽，故这不是真实链上的 trigger 概率；但在这个 synthetic initializer 下，trigger 已不是可忽略事件，也不能按原 handoff 将 hybrid 直接退休。需要区分“真实 overlap 为零”与“有限噪声 initializer 是否落到 fixed-chart `log|Z0|<-12` 越界区域”。

按实际触发器从这 24 个 panel 中选出全部 **30 个越界起点 / 10 个 panel**，进行条件性 full-fit：重捕获原始 panel bytes，重跑 initializer 以核对起点，再对 fixed op0、global largest pivot 和 hybrid 使用相同矩阵、协方差、bounds、TRF、三个既定 start 和 `67/67` rank validity。固定 chart 起点越界时保留为 pre-optimizer abstention。该分析是看过 initializer 触发结果后定义的条件 case series，不是独立 holdout，也不估计无条件图表排名。

![Conditional full-fit results on every triggered start](f_lane_pivot_chart_nt32_hybrid_activation_fullfit_20261128_v1/hybrid_activation_fullfit.png)

文字流程：`核对 activation report 的所有 artifact hashes -> 选取全部 30 个 fixed 越界起点 -> recapture 30/30 source bytes -> initializer 重建与保存值差 0 -> 90 行配对 chart 结果（含 30 个 fixed abstentions） -> completion / solver-cap / point-error gate`。

| Chart | planned | valid | failed | abstained | 有效拟合的 median `|F-F_truth|` | median solver evals（有效拟合） | max-nfev failures |
|---|---:|---:|---:|---:|---:|---:|---:|
| fixed op0 | 30 | 0 | 0 | 30 | n/a | n/a | 0 |
| global pivot | 30 | 26 | 4 | 0 | `8.7090577e-5` | 95.5 | 4 |
| hybrid | 30 | 27 | 3 | 0 | `8.7090619e-5` | 119 | 3 |

hybrid 在这个触发条件样本中比 global pivot 多 1 个有效全拟合，max-nfev 失败少 1 个；两者有 26 对共同有效拟合，其绝对 force-error 差的中位数为 `2.42e-10` lattice units。hybrid 的总体 median point error 高 `4.19e-11`，且 median solver evaluations 为 119 vs 95.5。事前写入的严格 gate 因 median error 略高而给出 **NO_PRIMARY_PROMOTION**。这个点误差差异不是经校准的不确定度或显著性检验；我们保留 gate 的原判，不事后放宽门槛。结论仅支持将 hybrid 保留为一个**条件性越界救援候选**，不能替代 global pivot 成为 primary chart。报告含全部 90 行、图、profile capture、20/20 initializer fits；artifact hashes **41/41**、source hashes **14/14**。

本轮 activation 定向测试 **3 passed**；最终完整 PR #6 CPU suite **613 passed in 82.89 s**。诊断全程为 synthetic CPU-only，没有生产或 sealed Wilson bytes、GPU 或 QUDA；C finite-`T` Creutz 与 F ground-state force 仍分轨，双 lane=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**下一个有信息量的 CPU 边界：**停止在同一 exact-zero panels 上继续挑起点或重跑拟合。若要决定 hybrid 是否值得保留为常用的 numerical chart，而不只是罕见的越界 fallback，应先冻结一套**新的** toy generator：在固定 `log|Z0|=-12` bound 两侧放置 exact-zero 与非零小 overlap，维持其他算符提供独立 phase anchor，并改变 eigenvalue gap 或噪声而不是只加 seeds。预先声明 fresh seed IDs、协方差、所有三个 chart 和 start、`nfev` budget、分母及 rank 条件；主要报告 valid/failed/abstained、max-nfev 率、solver evals、条件数与图文诊断，force point error 只列描述性结果。只有当同一条件下 hybrid 可重复减少 fixed abstention、又不出现 global pivot completion 损失及明显成本恶化时，才作为可选 fallback 保留；未达到则停掉 hybrid 扩展，不把它升级为物理估计器。生产 source/action convention、matched-`N_t=32` thermal/mixed q/h/x 独立上界、正 force reference、uncertainty budget、review 与 open-calibration 授权仍未由这些模拟给出。

### 2026-11-29 fresh overlap-bound × excited-spacing paired screen

为执行上节的下一条 CPU 边界，我冻结了三种 target overlap 真值与两个 excited-state spacing 的 full-fit 方案，再生成 **24 个新面板**：每个 overlap × spacing 格 4 个配对 seeds（`202611281701–202611281704`）；每 panel 96 个有序 blocks，AR(1) `rho=0.5`、relative matrix noise `0.003`。目标 transition 为 `R=2,m=0,n=2,operator=0`，真值分别为 `0`、`e^-13=2.2603e-6`（fixed chart 下界 `e^-12=6.1442e-6` 以下）和 `e^-11=1.6702e-5`（下界以上）；同一 transition 的 operator 1、2 overlap 保持非零，继续提供相位参照。静态激发态间隔为原 toy `E_2-E_1=0.35` 或压缩到 `0.12`；只改目标 R 的激发态，ground-state force truth 不变。每个 seed 的 standardized innovations 跨六格配对。协议、门限和逐 panel DGP receipts 在拟合前保存。

文字流程：`预先冻结 overlap/spacing 网格和 advance gate -> 24 个 panel -> raw matrix/manifest/lane-contract capture -> matched-Nt32 per-R initializer -> 3 starts × fixed op0/global pivot/hybrid -> 216 个完整计划拟合 -> 汇总有效/失败/弃权、max-nfev、solver evals、condition 与描述性 force error -> 图文和逐文件 SHA-256`。图文报告、完整 CSV 和 raw panels 位于 [`f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md`](f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md)；[诊断图](f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/hybrid_stratified_comparison.png)。Artifact **84/84**、source **12/12** hashes 匹配；24/24 initializer panels 有效，216/216 full-fit rows 写入。

| overlap truth | spacing | fixed / hybrid valid (of 12 each) | global pivot valid (of 12) | median solver evals, fixed/hybrid vs pivot | median valid force-point error, fixed/hybrid vs pivot |
|---|---|---:|---:|---:|---:|
| `0` | nominal `0.35` | `9/12` | `12/12` | `265.5` vs `133` | `3.48593e-4` vs `5.13014e-4` |
| `0` | compressed `0.12` | `9/12` | `9/12` | `520.5` vs `159.5` | `3.58833e-4` vs `3.58832e-4` |
| `e^-13` | nominal `0.35` | `9/12` | `12/12` | `256.5` vs `135` | `3.48591e-4` vs `5.13013e-4` |
| `e^-13` | compressed `0.12` | `9/12` | `9/12` | `540.5` vs `154` | `3.58823e-4` vs `3.58830e-4` |
| `e^-11` | nominal `0.35` | `9/12` | `12/12` | `249.5` vs `132.5` | `3.48581e-4` vs `5.13008e-4` |
| `e^-11` | compressed `0.12` | `9/12` | `9/12` | `548` vs `158` | `3.58817e-4` vs `3.58816e-4` |

总计 fixed/hybrid 各 **54/72 valid、18 failed、0 abstained**；global pivot **63/72 valid、9 failed、0 abstained**。45/45 失败均达 `max_nfev=2000` 且 local Jacobian rank 为 `67/67`。所有 24 个 `N_t=32` target initializer 输出 `|Z_0|=0.02456–0.06394`，约为 fixed chart 下界的 **4.0×10^3–1.04×10^4** 倍；hybrid 在全部 **72/72** starts 都没有切换 alternate pivot，所以其 CSV 输出与 fixed chart 一样。也就是说，这批 DGP 的真值确实跨过 `e^-12`，但初始化器并未把参数送到边界附近，未形成 hybrid rescue 的实际压力测试。压缩激发态间隔时三 chart 的有效率均降为 `9/12`；nominal spacing 下 global pivot 为 `12/12`，而 fixed/hybrid 为 `9/12`。global pivot 的总体 median solver evaluations 为 `144.5`，fixed/hybrid 均为 `264.5`；其有效拟合 condition number median 为约 `1.10e5`，fixed/hybrid 约 `1.95e5`。point error 是小样本 toy 描述量：nominal 格中 pivot 的中位误差较大，压缩格中接近，不能据此作估计器优劣或 coverage 判定。

事前 gate **未通过**：hybrid 未能在任一格降低 fixed abstention（本轮没有 fixed abstention），整体 completion 输给 global pivot，成本也超过其 1.2 倍界。决定是**不晋升 hybrid，不再扩相同噪声的 seeds**；保留它作为旧条件越界案例中的备用 chart。此 screen 的主要发现是“真实 overlap 位于界下”不足以触发 initializer-based chart rescue，以及谱隙压缩会在这套 toy / optimizer 下增加达到预算上限的失败；它不证明生产行为。下一条可行方法学边界若继续，应只在全新、预冻结的较低噪声 DGP 中检验 `e^-13` 非零真值能否使 initializer 实际越过 `e^-12`；仅对按事前规则触发的所有起点做条件配对 fit，并完整保留触发分母。若仍不触发，停止 chart 分支，转回 Wilson 两 lane 的误差预算与现有 source-bound 方案；不得再用同一 high-noise toy 追加 seed。报告为 synthetic CPU-only：production/sealed Wilson 未读取，GPU/QUDA 未运行，C finite-`T` Creutz 和 F ground-state force 保持分轨，双 lane=`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-29 低噪声初始化器触发边界：恢复报告后的完整分母

按上节继续做了一个新的低噪声 synthetic CPU 边界：relative matrix noise 从 `0.003` 降到 `0.0003`，使用新 seed `202611291701–202611291704`，其余六格 overlap × spacing、96 blocks、AR(1) `rho=0.5`、三组 starts、拟合协方差、固定 chart 下界 `e^-12` 和“只对全部 fixed-op0 越界起点做三 chart 配对拟合”的事前规则保持不变。生成 24 个 raw panel 并捕获输入；执行 48 个 matched-`N_t=32` per-R initializer fits，然后保留全部 72 个 planned starts。

![低噪声初始化器、chart 触发与初始化完成情况](f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1/low_noise_activation.png)

文字流程：`预冻结 6 格 × 4 fresh seeds 和 trigger rule -> 24 个 raw panels + source/hash capture -> 48 个 per-R initializer fits -> 72 个 planned chart starts -> 63 个可评估起点检查 fixed/global-pivot/hybrid bounds，9 个因 initializer 失败标成 N/E -> fixed 越界触发计数为 0 -> 条件 full fit 按事前规则为 0 行 -> 由保留 rows 重建报告和图`。

| Truth / spacing | 有效 initializer | 成功 `|Z0|` 范围 | Chart 可评估 starts | fixed OOB / conditional fit trigger |
|---|---:|---:|---:|---:|
| `0` / nominal `0.35` | `4/4` | `8.659e-4–4.025e-3` | `12/12` | `0/12` |
| `0` / compressed `0.12` | `3/4` | `5.141e-3–8.132e-3` | `9/12` | `0/9` |
| `e^-13` / nominal `0.35` | `4/4` | `8.682e-4–4.028e-3` | `12/12` | `0/12` |
| `e^-13` / compressed `0.12` | `3/4` | `5.139e-3–8.134e-3` | `9/12` | `0/9` |
| `e^-11` / nominal `0.35` | `4/4` | `8.824e-4–4.042e-3` | `12/12` | `0/12` |
| `e^-11` / compressed `0.12` | `3/4` | `5.124e-3–8.147e-3` | `9/12` | `0/9` |

总计 `21/24` panel initializer 有效、`3/24` 失败；因此 72 个 planned starts 中 **63 可评估、9 不可评估**。三个失败都在压缩谱隙 `E2-E1=0.12`、seed `202611291703` 的 `R=2` 拟合；均达到 initializer `nfev=1000` 上限，但 Jacobian rank 仍 `18/18`，同面板 `R=3` initializer 成功。failed starts 在 TODO、报告和图中分开标识，不计成“未越界”。在 21 个成功 panel 中，`|Z0|=8.659e-4–8.147e-3`，为 `e^-12=6.144e-6` 下界的 **141–1326 倍**；即使非零真值低于界 `e^-13`，此 toy initializer 仍把坐标放在界上方。固定 chart 越界 `0/63`、pivot 越界 `0/63`、hybrid 切换 `0/63`，故按 frozen trigger 没有条件 full fit。决策为 **NO_TRIGGER_STOP_CHART_BRANCH**：低噪声也未证明 hybrid 的常用价值，不再对同一 screen 追加 seeds 或拟合；这仍不排除生产样本触发，也不是覆盖率校准。

执行已保存所有 raw panels、initializer/start CSV、DGP receipts 与恢复记录。第一次报告汇总因 failed initializer 的可选 pivot count 为 null 而中止；后续将布尔/计数缺失保留为 N/E，从保存行重画图、重写 README 与 summary，没有重跑任何 panel、initializer 或 full fit。报告 manifests 核对 **85/85 artifacts**、**15/15 source files**，`py_compile` 通过。完整报告见 [`f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1/README.md`](f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1/README.md)，输入和每项结果分别见 `panel_summary.csv`、`initializer_results.csv`、`start_activation.csv`；recover 过程在 `execution_recovery.json`。本 screen 不用生产或 sealed 数据，不运行 GPU/QUDA，Wilson C finite-`T` Creutz 与 F ground-state force 继续分轨且均为 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**状态账本边界已补齐：**现在每个 planned start 显式输出 fixed/pivot `IN_BOUNDS / OUT_OF_BOUNDS / NOT_EVALUABLE`、hybrid `OP0_IN_BOUNDS / ALTERNATE_PIVOT_IN_BOUNDS / OUT_OF_BOUNDS / NOT_EVALUABLE`，以及条件拟合规则 `TRIGGERED / NOT_TRIGGERED / NOT_EVALUABLE`；panel 表另记录 initializer `VALID / FAILED_OR_ABSTAINED`。汇总图文也分别给出 63 个可评估、9 个 N/E，避免把失败 initializer 误算作未越界。该 change 仅从已保留 CSV 派生状态列、重新生成 summary/README/图和 hashes，不重新生成数据或拟合。

**下一步边界：**chart activation 这条 CPU toy 分支到此停止，别再把噪声或 seed 网格扩成无尽的模拟。下一项可做的是把同一显式状态合同接入 transition-level production summary，并将 failure budget、源/source convention、独立污染界、正 force reference 和误差预算一并冻结；真实 chain/source 依赖、`gamma_ps` 与初始 TV 独立性、有限-T 热态/混态界、独立 review 与授权仍是未决 gate，保持 sealed 输入关闭。报告的完整图文、CSV 和 hash closure 仍是 synthetic CPU-only，不改变 Wilson 两 lane 的 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED` 与 `physical_score=null`。

### 2026-11-29 transition-level chart status handoff

把显式 bounds 账本接到 [`f_lane_transfer_trace_reader.py`](f_lane_transfer_trace_reader.py)：读取同一 immutable snapshot 中拟合摘要给出的全部 overlap vectors 后，逐个 `(R,m,n)` 输出 fixed operator-0、global largest-pivot 和 hybrid 的 bounds 状态，并另保留原先 `R×kernel×T×N_t` 的 q/h/x 分母。`log|Z_pivot|` 使用 `[-12,4]`，其余复坐标的 real/imaginary 分量使用 `[-5,5]`，与既有 paired CPU chart 比较的 bounds 一致。非有限或不可解析的 transition vector 标为 `NOT_EVALUABLE`；可计算但超坐标界的标为 `OUT_OF_BOUNDS`；hybrid 仍按既有规则只在 operator-0 锚低于下界时切换最大分量。这里的状态仅是给定拟合点的数值参数化可行性，不定义任何物理 overlap floor。

![Transition-level chart status on one explicit deterministic fit-summary fixture](f_lane_transfer_trace_status_20261129_v1/transition_chart_status.png)

文字流程：`captured manifest + fit summary + selected lane contract -> strict hash/schema/split/axis checks -> 18 个 (R,m,n) overlap vectors -> fixed / global pivot / hybrid 状态账本 -> 独立保留 24 个 q/h/x cells -> diagnostic only`。图中红色格是 OOB，灰色格为 N/E；本次正向 fixture 无 N/E，因此灰色图例只对应负例测试。

| Chart | IN bounds | OOB | N/E |
|---|---:|---:|---:|
| Fixed operator 0 | 15/18 | 3/18 | 0/18 |
| Global largest pivot | 17/18 | 1/18 | 0/18 |
| Hybrid | 16/18（op0 15 + alternate 1） | 2/18 | 0/18 |

fixture 明确包含三个不同边界：一个 operator-0 低于 `e^-12`、但最大分量 chart 与 hybrid 都可表示；一个三分量都低于下界、三种 chart 均 OOB；一个非 pivot 复坐标大于 `5`，global pivot 可行而 hybrid 因其只触发低振幅 fallback 仍 OOB。这揭示 hybrid 当前只处理特定下界故障，不是通用坐标修复器；该单 fixture 不作 chart 性能比较。正例 q/h/x 为 `24/24`，负例将一个非有限 transition 标为 N/E，并让相关 q/h/x cells `20/24 valid、4 failed`；zero-ground-overlap 的原负例仍保留。新图、CSV、输入 bytes、源码快照及 manifests 在 [`f_lane_transfer_trace_status_20261129_v1/README.md`](f_lane_transfer_trace_status_20261129_v1/README.md)，源码 `5/5`、report artifacts 全量 hashes 由回归测试复核。transfer reader 定向测试 **14 passed**，覆盖 fixed/pivot/hybrid bounds、hybrid rescue、all-below-floor、非有限 transition 的 N/E/failed 分母及报告哈希。

这关闭的是**精简 fit-summary 消费端的 transition-level 状态输出**。producer schema 到 consumer 的软件桥接已于下文完成；真实 source/sink 与 insertion 时间约定、source/operator basis 顺序、链与 block 依赖或初始 TV、失败预算的生产阈值、有限-$T$ 热态和 mixed 污染独立界、正 force reference、统计与模型误差分配、独立 reviewer 及授权仍未解决。没有合格的 open calibration receipt 前不得读取 sealed bytes、不得填造生产分母或标成 PASS。C finite-$T$ Creutz 与 F ground-state force 仍分轨，双 lane `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-11-29 transition reader output schema v2

因为结果新增 `transition_chart_contract` 和逐 transition rows，consumer result schema 从 `wilson-f-transfer-trace-reconstruction-v1` 提升到 **v2**；当时输入仍是精简 fit-summary。保留 v1/v2 图文及源码快照，不覆盖历史；v2 的 18-transition / 24 q/h/x fixture 数值与 v1 相同。随后 consumer 继续升到 **v3**，见下文。

### 2026-11-29 actual producer → transfer reader 闭环（合成 CPU）

此前公开的 `f_lane_two_sector_fit_candidate.py` 实际输出是完整 `wilson-f-two-sector-fit-candidate-v1` 对象，能量和复 overlap 位于 `spectrum_fit`，而 `f_lane_transfer_trace_reader.py` 只接受另一个精简 fit-summary schema；它们此前**没有真实调用连通**。本轮补入 producer `fit_contract.kernel_order`，并让 reader 严格识别完整候选 schema：检查状态、uncertified/null score、完整秩、`R/N_t/T/state/kernel` 轴、24 个 producer q/h/x rows 与分母，再从同一 captured bytes 的 `spectrum_fit` 重算。旧精简 summary 路径继续受严格 key/schema 检查。对 producer 初始化失败、全 fit 失败或 rank-deficient 结果，reader 保留 24 个 q/h/x cell 为 `NOT_EVALUABLE` / abstained，并保留两态模型下 8 个 transition 的 N/E 状态；不把拟合失败误记为零污染或越界通过。consumer 输出现为 `wilson-f-transfer-trace-reconstruction-v3`。

图和复现流程见 [`f_lane_producer_reader_integration_20261129_v1/README.md`](f_lane_producer_reader_integration_20261129_v1/README.md) 与 [pipeline 图](f_lane_producer_reader_integration_20261129_v1/producer_reader_flow.png)。文字数据流：`96 个固定 seed 的 toy raw-matrix blocks -> immutable producer input snapshot -> full two-sector fit candidate -> immutable transfer snapshot -> strict producer schema/axis/hash validation -> 24/24 producer q/h/x 与 reader 重算 -> 72 个分量一致性比较 -> certification gate abstain`。拟合 Jacobian rank 为 `45/45`，实际候选有 8 个 `(R,m,n)` transition vectors；producer/reader 均保留 `24/24` cell，72 个比较分量最大差 `0`（容差 `1e-12`）。producer 与 reader 复用同一个 `_component_values` 函数，因此此零差只验证对象 schema、轴映射与序列化闭环，**不是独立公式复核**。完整 producer 原始输入和候选 bytes、reader 输出、六项源码 snapshot 与 artifact SHA-256 均已保留；状态汇总见 `summary.json`。

新增的聚焦 producer/consumer 与 reader 测试共 **24 passed**。全 PR #6 CPU suite **623 passed in 92.17 s**；没有 GPU/QUDA。测试覆盖有效候选的 24-cell/8-transition 连通、失败拟合全量弃权、既有精简输入、hash/split/schema 拒绝、图文报告 hash 与分母。失败合成例只改状态字段验证拒绝传播，不是额外的失败率实验。新的 transition-chart 报告 [`f_lane_transfer_trace_status_20261129_v3/README.md`](f_lane_transfer_trace_status_20261129_v3/README.md) 延续原 deterministic fixture；历史 v1/v2 报告留存不覆盖。

该闭环仍是 96 个从 toy transfer model 加 Hermitian Gaussian noise 生成的合成 blocks，不是独立 gauge 配置；不证明有限样本覆盖、raw exporter source/sink 约定、物理 overlap 下界、独立热态/mixed 污染界、基态力不确定度或真实链 provenance。报告明确记录 `physical_measurement_denominator=0`、certification gate `0/1 valid, 1 abstained`、`certified=false`、`physical_score=null`。下一位 agent 的首项研究边界不再是重做 producer/reader schema 对接，而是取得可授权的 open calibration source receipt 后核验 exporter 时间/算符约定与真实依赖；再分别建立有限-$N_t=32$ thermal/mixed 污染界、正 force reference、统计/模型误差预算和 independent review。sealed inputs 继续关闭，C Creutz 与 F ground-state force 继续各自 `NOT_READY/UNCERTIFIED`。

### 2026-11-29 同快照原始输入→拟合→q/h/x 字节闭环加固

对上节集成路径复审发现，v3 reader 只捕获了 producer 候选 JSON；虽保存了其嵌入的原始输入 SHA-256，却没有验证同一 `SourceByteSnapshot` 中的 raw manifest / NPZ / lane-contract bytes。这不能证明 producer 声明引用的就是可复现的那组原始文件。现将三项 producer 原始文件与 transfer manifest、fit result、lane contract 一起捕获，要求 6 项 SHA 均闭合；并逐项核对 producer 结果内的 `manifest/raw_matrices/lane_contract` 哈希、producer manifest 的 matrix/contract 哈希和 split、transfer protocol hash。精简 fit-summary 路径仍保留三文件模式。reader 输出 schema 升为 `wilson-f-transfer-trace-reconstruction-v4`。

集成报告 [`f_lane_producer_reader_integration_20261129_v2/README.md`](f_lane_producer_reader_integration_20261129_v2/README.md) 现在把 `manifest.json`、`raw.npz`、producer lane contract 与 consumer 三文件并排留存；图中的六文件 byte chain 仍沿用 96 个固定 seed toy blocks。producer 与 reader 重算 `24/24` cells、8 个 `(R,m,n)` transitions；72 个 q/h/x 分量最大差为 0。恶意替换 captured raw NPZ 的测试在任何 q/h/x 计算前拒绝。这里验证的是跨阶段字节一致和接口完整性，source hash 本身不认证 exporter 身份、物理约定或授权。

reader 与 producer 聚焦测试最终为 **24 passed**（包含 full raw-byte handoff、破损来源拒绝和失败分母弃权）；报告 hash 回归覆盖六个当前源码文件与完整 raw/fit/input artifact。transition-chart fixture 的当前输出 schema 报告为 [`f_lane_transfer_trace_status_20261129_v4/README.md`](f_lane_transfer_trace_status_20261129_v4/README.md)；早期 v1–v3 收据原样保留。

下一步只需在真正获准的 open calibration package 上复用这条同快照字节链，再审 source/sink/orientation、operator basis、chain/block dependence、matched-`N_t=32` thermal/mixed contamination、正 force reference 和预算。当前仓库没有因此获得生产测量；`physical_measurement_denominator=0`、certification `0/1 valid, 1 abstained`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、两 lane=`NOT_READY/UNCERTIFIED`、`physical_score=null` 继续有效。

### 2026-11-29 独立有限-$N_t$ 公式复算与 raw-byte 报告更新

继续复核上一节 byte-chain 后，注意 producer-reader 的 72 分量零差仍共用同一个 `_component_values` 实现，不能单独发现该共同 helper 内的公式错误。为补上这条软件验证，`tests/test_wilson_f_lane_two_sector_fit_candidate.py` 新增直接从保存的双扇区谱数据分别求和 `q/h/x`、有限-$N_t$ 配分函数、完整/基态迹比、`delta_log` 与重构误差的计算；该 helper 不调用 reader 的分量函数。合成报告 [`f_lane_producer_reader_integration_20261129_v3/README.md`](f_lane_producer_reader_integration_20261129_v3/README.md) 及图 [`producer_reader_flow.png`](f_lane_producer_reader_integration_20261129_v3/producer_reader_flow.png) 给出：producer/reader 的 24/24 cells 与 72 个共享 helper 分量一致，独立公式复算 24/24 cells、168 个分量，最大绝对差 `2.22e-16`（容差 `1e-12`）；六项来源字节哈希全部闭合，45/45 Jacobian rank，8 个 transition 向量保留。该图也标出认证 gate 为 `0/1 valid, 1 abstained`。

新增报告保存 input/producer/reader bytes、公式计算源码 snapshot、artifact hashes，并采用独立 v3 目录，不覆盖 v1/v2 历史收据。reader/producer 聚焦测试 **24 passed**，全 PR #6 CPU suite **623 passed in 112.28 s**；`py_compile` 与 `git diff --check` 通过。此处的“独立”仅指不同的公式代码路径和逐项实现，并非独立物理数据、独立拟合或 coverage 校准；toy blocks 仍不代表 gauge configurations。没有 production measurements、GPU/QUDA、外部 source 身份审计或授权证明，所以 C finite-`T` Creutz 和 F absolute stout ground-state force 仍分别 `NOT_READY/UNCERTIFIED` 与 `GROUND_STATE_FORCE_UNCERTIFIED`；sealed inputs 继续关闭。

### 2026-11-29 六条 distinct source path 口径复核

对 v3 报告的来源分母再做路径级核对后发现，source snapshot 有六个名称，但 producer 和 consumer 的 lane-contract 名称当时映射到同一文件；故 v3 的 `6/6` 实际是六个来源角色/别名，并非六个 distinct paths。v3 作为原收据保留，不改写。现将合成 handoff 中 producer 原始 contract bytes 单独保存为 `producer_lane_contract.json`，consumer contract 仍保存为 `lane_contract.json`；两份文件字节相同但路径不同，合计六条 distinct captured source paths。reader 仍逐项核对 producer manifest、候选结果、split 和两份 contract 的 hashes。

更新报告 [`f_lane_producer_reader_integration_20261129_v4/README.md`](f_lane_producer_reader_integration_20261129_v4/README.md) 与图，完整保存六份输入文件、源快照和 artifact hashes；direct finite-`N_t` 公式复算仍为 `24/24` cells、168 分量、最大差 `2.22e-16`，producer/reader 72 分量共享 helper 比对为零差，certification gate 仍 `0/1 valid, 1 abstained`。测试另外断言两份 contract 是不同路径且字节相同。此修正只收紧文件计数表述与测试，不提供源身份认证、真实 production input 或物理证据。

v4 对应的 Wilson 定向回归 **24 passed**；PR #6 最终全套 CPU 回归 **623 passed in 117.76 s**，报告哈希测试已核对 v4 当前源码快照和所有 artifacts。`py_compile`、`git diff --check` 均通过；未运行 GPU/QUDA，未读取生产或封存输入。

### 2026-11-29 producer manifest 内部交叉链接负控

再次逐条审查 v4 来源链后，给已实现的 manifest 矩阵 SHA、lane-contract SHA、split 一致性校验补上真正触达语义分支的负控：测试先篡改 manifest 内部字段，再同步重算 producer 候选引用的 manifest SHA 和 consumer fit/manifest SHA，使单纯的外层 byte-hash mismatch 无法替它通过；reader 必须因 `matrix_sha256`、`lane_contract_sha256` 或 `split_id` 与同快照证据不一致而拒绝。原有一个 NPZ 篡改例也扩为对 producer manifest、raw NPZ、producer lane contract 三个捕获角色逐一改字节并检查早期拒绝。

这是完整链路 integrity 的 CPU regression，不增加新的数据生成或物理判断。新报告 v5 在 [`f_lane_producer_reader_integration_20261129_v5/README.md`](f_lane_producer_reader_integration_20261129_v5/README.md) 保存修改后的测试源码快照，并沿用相同的真实执行流程：6/6 distinct paths、24/24 cells、168 个直接公式比较、最大误差 `2.22e-16`、gate `0/1 valid`。下一步依旧是获准 open calibration source receipt、真实污染/力参考与独立 review；不得以更严的 synthetic integrity regression 升级 C/F 的 `NOT_READY/UNCERTIFIED`。

新增的 producer-handoff 与 manifest cross-link 定向 tests **27 passed**；PR #6 全套 `python -m pytest -q tests` **626 passed in 99.40 s**，`py_compile` 和 `git diff --check` 通过。v5 的报告回归验证全部 6 条 distinct source paths、源快照和 artifacts；PR 未提供远程 CI checks 或独立 reviewer 记录。

### 2026-11-30 F-lane signed rectangle contamination envelope

按前一节要求，把 Creutz 四角的符号结构做成独立的代数比较器与图文报告：[`f_lane_sign_aware_envelope.py`](f_lane_sign_aware_envelope.py)、[`f_lane_sign_aware_envelope_screen.py`](f_lane_sign_aware_envelope_screen.py)，完整报告见 [`f_lane_sign_aware_log_envelope_20261130_v1/README.md`](f_lane_sign_aware_log_envelope_20261130_v1/README.md)。固定顺序 `(W36,W35,W26,W25)` 的系数为 `(-,+,+,-)`；在每角 correction `0<=d_j<=b_j` 时，signed rectangle 是 `[-(b36+b25), b35+b26]`，相同上界 `b` 的绝对半宽为 `2b`，而旧逐角三角界为 `4b`。

屏查覆盖 5 类四角上界图样 × 4 个比例，共 **20/20** 个确定性代数情景；报告图同时画出四角符号、旧/新分量界和总预算。仅把当前合同 cap 当假设输入 `q=.015,h=.015,x=.01,f_L=1` 时，旧总界 `0.2189102234`、signed 候选界 `0.1384414263`，均超过总 10% gate，component gate 也未全过；production gate planned/valid/failed/abstained=`1/0/0/1`。新增 Wilson 定向测试 **10 passed**。这证明 rectangle interval 计算和边界检查，不放宽生产 reducer/gates，也不认证 joint-fit absolute stout ground-state force 的误差。

共用的路径块代数另由[有限状态审计报告](../path_block_markov_operator_20261130_v1/README.md)检查：36/36 个算子范数比较的最大差为 `1.11e-16`，9/9 个所选 pseudo-gap 下界通过直接贡献比较，9/9 个初始 TV 恒等式的最大差为 `2.08e-17`；它只是 updater-to-block 的条件推导屏查。C 仍需真实 SU(3) `[-1/2,1]` 支持下的 dependence/MBB coverage 收据；F 仍需 estimator-matched source/reference、谱/热污染和正参考力下界、真实 force budget 与独立 reviewer。C/F 均 `NOT_READY/UNCERTIFIED`，`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

PR #6 全套 CPU 回归 **639 passed in 101.52 s**；Wilson signed-envelope 聚焦测试 **10 passed**，与路径块测试合计 13 项；本节 Wilson 报告与共享路径块报告的 artifact hashes 各 **9/9** 匹配。该结果不替代生产数据/误差预算门。

### 2026-11-30 理论依赖复核：SU(3) sharp support、路径块 gap 与 F 污染界

本轮接受用户“自行补全理论规则”的授权，修正 C-lane 一项会使真实有限样本界不保守的支持错误，并给 C/F 记录可选解析依赖和污染桥。没有读取生产或 sealed loops、没有运行 GPU/QUDA。

**C-lane SU(3) 支持域更正。**规范化 fundamental trace `W=ReTr(U)/3` 的精确支持为 `[-1/2,1]`，不是 `[-1/3,1]`。若本征值为 `e^(ia),e^(ib),e^(-i(a+b))`，则 `3W=cos(a)+cos(b)+cos(a+b)`；令 `u=(a+b)/2,v=(a-b)/2`，其未归一化实迹为 `2 cos(u)cos(v)+cos(2u)`，对 v 取最小值后为 `2|cos(u)|^2-2|cos(u)|-1>=-3/2`。上界 3 在 `U=I` 达到，下界 `-3/2` 在 `U=e^(±2pi i/3)I` 达到。线性空间/原点平均保持这个闭区间。对实际空间 stout 的 `(R,T)=(2,5)` 观测，取每个空间 link 为 `D=diag(1,z,z^2)`、时间 link 为循环置换 `S`、`z=e^(2pi i/3)` 且 `DS=zSD`：空间 plaquette 为 I，所以空间 stout 不改 D；矩形 holonomy 给 `W(R,T)=Re(z^(RT))`，于是 `(2,5)` 平均值可在每个方向和起点都等于 `-1/2`。Wilson 有限 beta 的 Haar 密度在此配置邻域为正，因此 `-1/3` 也不是几乎处处有效的界。

已修正 [`c_lane_markov_support_bound.py`](c_lane_markov_support_bound.py) 使用映射 `f=(W-1/4)/(3/4)`，将单一 loop 均值半径从 `(2/3)r_N` 改为 `(3/4)r_N`；旧区间低估 `12.5%`。新解析图文见 [`c_lane_markov_support_bound_20261130_v1/README.md`](../../results/wilson_loop/c_lane_markov_support_bound_20261130_v1/README.md)，planned/valid/failed/abstained=`96/7/0/89`，全为假设敏感度格而非测量；最乐观 `gamma_ps=1`、loop mean floor=1 时，为达到 Creutz half-width `.02` 仍需 `279,574` 个 saved states。报告中的旧 v1-v3 样本量和图保留为历史，不再用作真实 SU(3) support 结论。

finite-dependence/colored empirical-Bernstein scripts 的 `[-1/3,1]` 是生成 Beta-copula 合成样本时**主动截窄的 toy support**，其 `4/3` width 只对该 toy DGP 有效；旧报告把它称为测量的 sharp SU(3) support 不正确。该生成器的 coverage 数仍只能解释为此窄 toy law 的条件结果，不能推广到物理 Wilson observables。后续若用浓缩不等式覆盖任意规范场 loop，须使用真实 width `3/2` 和正确的 affine map，或明确另行证明一个更窄的配置子集/分布支持 receipt。

**共用 path-block gap 替代证明。**对实际 saved-state kernel `P`、平稳律 `pi` 和固定的 nonoverlap path blocks `B_j=(X_(jL+1),...,X_((j+1)L))`，诱导块链 `K_L` 满足 `||K_L^k-Pi_B||_2=||P^((k-1)L+1)-Pi||_2`，所以 `gamma_ps(K_L)=sup_k[1-||P^((k-1)L+1)-Pi||_2^2]/k`。若经审核 `||P^m-Pi||_2<=beta<1`，取 `k=1+ceil((m-1)/L)` 得 `gamma_ps(K_L)>=(1-beta^2)/k`。从初态 `nu_b` 生成一整块的 TV 与 `||nu_b-pi||_TV` 相同；有 L2 warm-start `M` 时烧掉 `b` 块可用 `TV<=M/2*beta^floor(bL/m)`。这能为 C dependence receipt 或 F block-chain dependence receipt提供更短的证明路径，仍须真实 updater、stationarity、保存节奏、初态及固定观测 map；C 的 bootstrap coverage calibration receipt与此 Markov gap是两件事。确定性 cold start 无 warm-start 证明时仍 abstain。同链训练、路径间自适应或跨块随机状态须纳入条件初态/增广 kernel。

数据流图（文字）：`实际链 P/pi 与保存 cadence -> m-step contraction receipt -> 固定路径块 L -> 推导 block gamma_ps 和初态 TV -> C fixed-loop mean / F paired spectral-fit bounds -> 各自 calibration & review gates`。不得把这个定理当作从现有 HMC 配置数、ESS 或 synthetic AR(1) 推得的 gap。

**F-lane 可收紧的代数界（条件候选）。**有限-$N_t$ 正 transfer trace 令每个角点的 log correction `d_j=log(1+q_j+h_j+x_j)`，若 `0<=d_j<=b_j`，Creutz 符号向量按 `(W36,W35,W26,W25)` 为 `c=(-,+,+,-)`，则 `sum c_j d_j` 的矩形最紧界是 `[-(b36+b25), b35+b26]`。若四角都有同一上限 `b`，绝对界为 `2b`，而全角三角不等式用 `4b`；单角 `b_j` 可取 `log(1+q_U+h_U+x_U)`，按 q/h/x 分配时仍保留逐项非负上界。此改进须经 force stencil reviewer 和代码合同复核，当前 force reducer 保持更保守的可审查界，不据此把原有 `1.5/1.5/1.0%` gates 自动放宽。

仅对正前向谱，若总 overlap ratio `Q=sum r_n` 且 gap `Delta_n>=Delta_min`，则 effective-energy 的 forward contamination 满足 `deltaE_q(T)<=log(1+Q*max_(Delta>=Delta_min){exp(-T Delta)(1-exp(-Delta))})`，最大点在 `max(Delta_min,log(1+1/T))`。matched `N_t=16,32` 另有条件式：写 `D_N=Z_N C_N=A+H_N`，其中 `A=G_0(1+q)`、`H_N=G_0(h_N+x_N)`；若 `q` 不随 `N_t` 变、`H_N≥0`、`H_32≤r H_16` 且 `r=exp(-16 epsilon_g)` 来自共同真空 gap `epsilon_g>0`，则 `u=(1-D_32/D_16)/(1-r)` 上界 `lambda=H_16/D_16`。从同源联合区间得到 `0≤u≤u_U<1` 后，只能推出 `log[1+(h_16+x_16)/(1+q)]≤-log(1-u_U)`。若要交给以 `G_0` 为分母的 component budget，还需独立 `q≤q_U`，此时 `h_16+x_16≤(1+q_U)u_U/(1-u_U)`；该比值不分辨 `h` 与 `x`，也不约束未建模谱态。`N_t=16/32` 若来自不同 ensemble/chain，不得按文件序号虚构 paired rows；须用真实 joint covariance/independent-chain block construction 计算比值区间。以上式只作用于明确声明的有限时谱 proxy；项目主 estimand 是 **absolute stout ground-state discrete force**，直接 joint-fit estimator 的偏差不能由 Creutz proxy 上界自动认证。需要 estimator-matched simultaneous intervals、遗漏态 bound、正参考力下界和独立审阅后，才能进既定 force 预算。

**后续任务边界。**C support 文本及生成器的 `[-1/2,1]` 修正已完成；接下来对真实 C calibration 必需的 gap/TV 与 MBB coverage 分别收据化，不重跑相同 toy grid。F 的 sign-aware envelope 纯代数对照已在本 TODO 后续 `2026-11-30 F-lane signed rectangle contamination envelope` 节完成，包含图、条件、完整分母和 production gate 状态。下一步应给出真实 source/reference、updater/谱、estimator-matched contamination 与独立 reviewer；未收到这些材料前 C 与 F 仍为 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-11-30 ILDG/JLDG exact-geometry catalog check

Pion 来源审计追加了对公开 QCDml facet catalog 的精确元数据查询：目录使用的尺寸字段格式为 `16/16/16/16`，ensemble API 对该值返回 `[]`，默认 size facet 也不含 `16^4`。查询没有请求任何 gauge binary；可从[JLDG 数据目录](https://www.jldg.org/ildg-data/index.html)打开[facet catalog](https://www.jldg.org/facetnavi/)复核。该结果仅限所查询 catalog，不能外推为全球没有 16^4、`beta=6.0` 纯规范 ensemble。

对 C lane，这意味着当前可审计搜索面内没有可直接消费的目标几何 raw ensemble；文献中参数相同但未识别出 raw package 的记录仍不能变成测量。对 F lane，外部条件更强：还要匹配/明确比较有限 `N_t` 源、估计器时间与算符约定、谱/热污染、正 force reference 和误差预算。文字流：`公开 size facet -> exact 16^4 query -> 0 returned -> 不取 raw bytes -> C/F source gate=1/0/0/1`。两条 lane 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed；下一个有信息量的动作是对获准 raw snapshot 复用既有 producer→reader byte chain，而不是再跑同类合成 coverage panel。

同一轮只读扫描 canonical project checkout 的 `.cache` 目录，四层范围内仅见 `.cache/pion_projection/propagators/` 且未列出任何文件，没有 `.cache/wilson_loop/`。这更新的是输入路径状态，不是 C/F 测量失败：Wilson raw-loop、matched-`N_t` 或 force-source bytes 的本地 source gate 仍为 planned/valid/failed/abstained=`1/0/0/1`。没有打开缓存内容、封存 split 或其他私有目录；C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。若获准 source 后到位，沿既有 producer→reader bytes 链和分 lane 误差预算推进。

### 2026-11-30 理论边界冻结：C bootstrap coverage 与 F 热项归一化/遗漏谱分开审

**目标：**把 finite-`T` Creutz 与 ground-state force 的可识别对象写清楚；**输入：**C `spatial_stout_rho0.10_n5, R=2,T=5` 四角均值及 `alpha_C=.025`，F `U_0(3)-U_0(2)`、`N_t=16/32` 与正 transfer trace 假设；**交付：**分别可验的 coverage、热项、遗漏谱依赖和图文流程；**完成判据：**只在 estimator-matched raw bytes、依赖/覆盖、污染、force reference 与独立 review 收据齐全后改变 lane 状态。

**C lane。**用户选择的是有限温 Creutz 量；不需要把它外推成 ground-state potential，也不得用 F lane 的 Nt32 谱拟合替换。`[-1/2,1]` SU(3) sharp support、共同四角路径的一次 initial-TV 付款及四个均值的正下界是 support-only log-box 的前提。该浓缩界可以给有限样本保守区间，但既定 circular MBB `L={2,5,10}` hull、无效 draws 删除与 near-zero log curvature 仍需独立 coverage receipt；真实 `gamma_ps`/TV 只描述链依赖，不证明这类 bootstrap 覆盖。若比较两种 route，图上应叠加四个正均值区间、Creutz log-box、锁定 MBB hull 和事前 `.02` half-width 门，并报告完整 block/invalid/abstain 分母。支持-only 规划已显示在最乐观输入下要 `279,574` saved states 才达到 `.02`；此数为假设 screen，不是实测门限达成。

**F lane 热项与基态项。**上节的归一化修正是后续实现的固定解释。若同一空间/算符定义下有正 trace，且 `Nt=16/32` 满足共同谱、共同 overlap、可核验的 `Z_32/Z_16`、真空 gap 和有限时热项单调关系，温度比值只约束 `G_0` 归一化之前的 combined increment；`q_U` 是转换到 ground-normalized `h+x` 的必要上界，`h` 与 `x` 仍需独立设计或联合建模。两 Nt 数据不共享 config ID 时，不按相同行号 bootstrap 配对；可分别构造边际同时集合并令每格 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$，由并集界控制乘积集合覆盖。此界不要求跨 Nt 独立；若采用更紧的联合集合，才需另交其依赖/覆盖证明。两套数据各自的 block covariance、失败分母仍须保留。

遗漏态可走两种可审计路线：其一，在事前固定的早时 `T0` 给正谱遗漏尾 `q_R(T0)≤Q_R,0` 和 `Delta_R≥Delta_min`，则 `q_R(T)≤Q_R,0 exp[-Delta_min(T-T0)]`，从而 `E_eff,R(T)-E_0,R≤log(1+Q_R,0 exp[-Delta_min(T-T0)])`；分别对 `R=2,3` 传播到 `U_0(3)-U_0(2)`，无已证明相关抵消时使用两侧绝对误差相加。其二，冻结物理上可辩护的谱类，对 estimator-matched raw-mean simultaneous confidence region 内所有正谱 profile 全局包络 `E_0(3)-E_0(2)`。仅用少数时间点的 `3×3` 正谱矩或收敛良好的局部拟合，不会单独排除弱 ground overlap/近简并遗漏态。任何路径都还要对正 reference-force 下界、q/h/x/model budgets 和统计总宽度出具同一 split 的分母与独立 review；有限时 Creutz signed rectangle 是另一个 proxy 区间，不能代替这个力的 estimator bridge。

文字流程：`C 同一路径四角 -> sharp support + gap/TV -> 四均值正下界 -> 独立 MBB coverage 或 support log-box -> finite-T C`；`F Nt16/Nt32 raw 3x3 matrices + Z_N / actual joint law -> q/h/x normalization -> early-time tail+gap or admissible-spectrum profile -> estimator-matched force interval -> positive reference + 4-corner budget -> ground-state F`。图需将 C 的 MBB/log-box 两个区间并列，将 F 的 `log[1+(h+x)/(1+q)]`、`q_U` 转换、遗漏谱包络和最终 force interval 分层绘出；所有图附 planned/valid/failed/abstained、hash 和所用 alpha/TV。

**可执行来源边界。**本地 `/data/jinchen/ensembles/S16T16` 与 PR #6 `.cache` 无输入，旧 `https://qcd.nersc.gov` 入口在本 host DNS 不可解析；MILC 公共 slide 称 Gauge Connection “moribund” ([slide](https://indico.hiskp.uni-bonn.de/event/40/contributions/857/attachments/331/562/MILC_Configurations_Gottlieb.pdf), lines 11–13)。因此本轮没有 C loops 或 F matrices；该可达性记录不是全球 archive 不存在的证明。任何之后出现的授权 raw snapshot 应先绑定独立 config IDs、exporter/source-sink 约定、字节哈希与计划分母，再调用已有 producer→reader。C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。


### 2026-11-30 理论约束与当前执行合同的最后一致性补遗

本节将 C/F 的估计量、support 与污染界压成可执行输入；这是方法约束，不是生产数据或物理 gate 通过。

**C lane：**主点仍为有限温 spatial-stout Creutz chi(R=2,T=5)=log W35+log W26-log W36-log W25；四个同配置的 loop means 先求均值，再取正均值的 log。SU(3) normalized fundamental trace ReTr(U)/3 的 sharp support 是 [-1/2,1]，所以单点归一化分数用 f=(W-1/4)/(3/4) 才落在 [-1,1]。此前的 v1 CPU support helper 已采用此 support，但还没有非零初始 TV 接口；后续 v2 已补入共同路径下的 TV 账单，见本 TODO 末尾。若四个 mean boxes 共用同一条完整路径，可对联合 target event 扣一次 TV，再将剩余 alpha_C 分到四个均值事件；否则不得把 stationarity 当已证。此 support-only 路线是 conservative fallback，必须同时报告 gap/TV 收据、四个正均值下界、Creutz log-box、样本数和完整 denominator。现有 MBB 的 invalid-draw<=1% 与 half-width<=0.02 只是数值门；删除/无效 draws 的条件化以及 L=2/5/10 hull 仍需独立 coverage calibration。

**F lane：**主 estimand 为绝对 stout 离散基态力 f=a_s*a_t*F=U0_stout(R=3)-U0_stout(R=2)，R_mid=2.5。按 (W25,W26,W35,W36) 顺序，其 signed stencil 为 (-1,+1,+1,-1)，主预算恰为四个 stout corners。Identity 提供 positive reference-force 下界并用于共谱/有限时污染一致性诊断；stout-minus-identity 不从绝对 stout 主力中相减。顶部第 17、19 行已据此修正；任何历史八角描述只解释为 stout-minus-identity comparison，不得复用作 absolute-force 证据。

在正有限-Nt transfer-trace 分解下，各角 d_i=log(1+q_i+h_i+x_i)>=0。若四角有同时上界 b_i，则有限-T Creutz proxy 的污染落在 [-(b25+b36), b26+b35]；这是 Creutz proxy 的 signed 区间，不自动给 joint-fit 的 ground-state force 认证。绝对力仍需 estimator-matched 的 force 与正 reference-force paired draws、真实 3x3 bare-operator cross-correlator、matched Nt=16/32 的 thermal/mixed-sector约束、遗漏态/谱模型界和 coverage receipt。预算保持 q/h/x/model=1.5/1.5/1.0/1.0%、statistical half-width<=5%、系统合计<=5%、线性总误差<=10%，positive reference-force simultaneous lower bound>0；F alpha=.025 按 contract 分到 primary force CI .00625、reference lower bound .00625、systematic cells 合计 .0125。四角主预算 waterfall、按 kernel/R/Nt 分面的 q/h/x 包络、两半径谱剖面和 source-to-gate 文字流程都须展示 planned/valid/failed/abstained。

图文数据流：C calibration bytes -> 四均值与 SU(3) support/依赖界 -> Creutz box 和独立 coverage -> C lane pass/abstain；F raw 3x3 matrices + Nt16/32 -> joint spectrum/overlap -> q/h/x/model + positive reference force -> 四 stout signed corners 与预算 -> F uncertified/pass。D0-99 development 只可补方法诊断，不能替代 calibration/confirmation。真实 C/F 原始测量、链 gap/TV、覆盖与污染 receipts、source/sink convention review 仍未到齐；维持 NOT_READY/UNCERTIFIED、F=GROUND_STATE_FORCE_UNCERTIFIED、physical_score=null，sealed inputs closed。


### 2026-11-30 C lane support-only Markov bound v2：共同路径初始 TV 账单

针对 v1 只按 stationary initialization 计算的缺口，`c_lane_markov_support_bound.py` 现在接受 `initial_law_tv_bound=delta_0`，`required_blocks` 也使用同一参数；v1 报告和图保留不覆盖，新 v2 的脚本、CSV、protocol、源码 snapshot、SHA-256 清单及三面板图位于 [`c_lane_markov_support_bound_20261130_v2/`](../../results/wilson_loop/c_lane_markov_support_bound_20261130_v2/)。

数学口径：stationary saved-configuration chain 下，现有 corrected Paulin Eq. (3.25) 与 `family=4` 先给出四个 loop mean 区间的联合事件，stationary family-wise failure budget 记为 `alpha_stat`。若四个 loop values 确由**同一 saved-configuration Markov path、同一首个保存配置与相同计划 ID**得到，而首个保存配置律 `nu_1` 有收据证明 `TV(nu_1,pi)≤delta_0`，则从首态到整条路径是同一个 Markov kernel 诱导的随机映射，故整条路径律也满足 `TV(P_nu,path,P_pi,path)≤delta_0`。对同一个四区间联合事件作一次事件概率转移，取 `alpha_stat=alpha_C-delta_0` 即得非平稳首态下的 lane failure bound `alpha_stat+delta_0=alpha_C`；不再乘以 4，也不另加 `2*delta_0` 均值 shift（此处的目标始终是 stationary ensemble means）。这条单次付款不适用于四个 loop 来自不同链/不同 saved IDs 的情况；那时需证明联合路径 TV 或累计相应界。`delta_0≥alpha_C` 时剩余 stationary 预算非正，代码拒绝输入。Paulin v5 Theorem 3.11 明示其适用对象为 stationary Markov chain；上述非平稳扩展是从共同路径 law 的 TV 数据处理不等式推得，不是把非平稳情形直接说成定理原假设。

三面板图的右图固定 mean-floor=`0.5` 与 `gamma_ps` 下界 `1/0.1/0.01`，横轴扫描 `delta_0=0,0.001,0.005,0.01,0.02`，竖线 `delta_0=alpha_C=0.025` 是拒绝边界。所需样本数按序分别为：`gamma=1`: `4,222,482 / 4,252,364 / 4,385,826 / 4,596,413 / 5,400,610`；`gamma=0.1`: `42,224,818 / 42,523,640 / 43,858,256 / 45,964,123 / 54,006,098`；`gamma=0.01`: `422,248,175 / 425,236,395 / 438,582,553 / 459,641,229 / 540,060,978`。每组下一点 `delta_0=0.025` 均因没有 stationary alpha 而 abstain。TV 规划分母为 planned/valid/failed/abstained=`18/15/0/3`；这 18 项是解析 planning cells，不是物理配置或覆盖试验。主 support 网格仍是 `96/7/0/89`，stationary 设定；物理 C source gate 仍 `1/0/0/1`。

定向测试实际为 **17 passed**，覆盖零 TV 与旧公式一致、非零 TV 恰扣一次、区间半宽/样本量单调变宽、`delta_0>=alpha_C` 和非法 TV 拒绝。v2 报告的 7/7 artifact hashes 与协议列出的源码 hash 均在本轮复核匹配。文字流：`固定同一 C loop path / IDs -> stationary 四区间 family event -> 输入首个 saved state TV 收据 delta_0 -> alpha_stat=alpha_C-delta_0 -> radius/log-box -> delta_0>=alpha_C 或任一正均值下界失败则 ABSTAIN`。本轮全套 PR #6 CPU 回归实际为 **646 passed in 99.20 s**（planned=646、failed=0、skipped=0）；`git diff --check` 通过。无原始 C data、gap receipt、initial-TV receipt或授权，本变更只完善公式/软件边界，C lane 仍 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-11-30 published `16^4, beta=6.0` leads: useful design evidence, no raw Wilson package

Three primary-paper leads now narrow the historical source search. Ueda et al. report quenched isotropic plaquette `beta=6.0`, periodic `16^4`, 100 gauge configurations, and averaging parallel-translated Wilson loops within each configuration. They form a Q\bar Q Wilson-loop matrix using APE basis links (`alpha=2.3`, `N_smr=0,8,16,24`) and extract potentials from generalized transfer-matrix eigenvalues ([manuscript](https://inspirehep.net/files/ed776755d1f0c5cb86b679a24a741d5c), pp. 5–6). Allés et al. report 150 quenched SU(3) configurations at the same geometry and coupling, with 150 sweeps between saved configurations, every sixth sweep a heat bath, and 1,000 thermalization sweeps ([Fermilab paper](https://lss.fnal.gov/archive/1997/pub/fermilab-pub-97-169-t.pdf), §2.1).
Yamamoto reports a third compatible study: quenched SU(3) plaquette action at `beta=6.0`, mainly `16^4`, 500 configurations, translational averaging and jackknife errors; the Wilson loops use APE-smoothed spatial links ([arXiv:0906.2618](https://arxiv.org/abs/0906.2618), §4).

| Lead | Potential reuse | Missing for this Wilson task |
|---|---|---|
| Ueda et al. | Exact `N_t=16` geometry/action/BC; reported Wilson-loop matrix and per-configuration translated-loop averaging may guide a reproducibility cross-check | No byte-level raw package/config IDs was found in the public manuscript pages. APE is not the frozen stout kernel. No matched `N_t=32`, estimator-matched absolute stout force, raw 3×3 bare-basis matrix snapshot, or block-level calibration receipts are supplied. |
| Allés et al. | Published update/thermalization metadata can inform an input manifest if the underlying run is ever identified | The paper studies gauge-fixed gluon Green functions; no raw gauge-file release was identified in the searched pages, and there is no matched `N_t=32` or stout force measurement. |
| Yamamoto, arXiv:0906.2618 | Larger reported sample (`N=500`), translated Wilson-loop averages, jackknife and APE static-potential workflow | No captured per-config loop path, IDs or raw gauge package was identified; APE is not stout and no matched `N_t=32` matrices or force intervals are provided. |
| DESY/JLDG catalogues | Search-scope evidence | The historical DESY page lists other sizes (including `16^3x24`, `16^3x32`, `16x39`, `24x39`); current JLDG pages describe seven full-QCD datasets. These do not establish global nonexistence and do not provide the requested exact package ([DESY](https://www.desy.de/user/projects/Lattice/SharedData.html), [JLDG](https://www.jldg.org/ildg-data/index.html)). |

This is source-method context only. In particular, the paper's reported Wilson-loop averages cannot estimate the dependence-aware C-lane coverage or the F-lane contamination/force intervals; do not digitize summary plots and treat them as a path sample.

Text flow: `published exact-geometry lead -> no retrievable raw bytes / saved IDs in searched pages -> no per-block C loops or matched-Nt 3x3 stout matrices -> source gate 1/0/0/1 -> C/F remain abstained`.

Next implementer: do not repeat the synthetic chart/profile scans recorded above. If an authorized raw package is located, first capture gauge and exporter bytes plus trajectory IDs, then rebuild C's four loop series `(W25,W26,W35,W36)` on the identical saved path and send them through the corrected `[-1/2,1]` support, initial-TV and dependence-aware coverage readers. For F, require the same immutable estimator-matched `N_t=16/32` 3×3 bare-operator matrices, source/sink convention review, positive reference-force lower bound, omission/thermal/mixed contamination intervals, and full force-budget waterfall. Every diagnostic must include a graph or the above text-flow, exact P/V/F/A denominators, source hashes and the abstention reason. Do not contact data owners or infer raw bytes from paper summaries without user authorization. C and F remain `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

### 2026-11-30 理论依赖补充：C 无效 bootstrap completion 与 F combined thermal/mixed bound

**C：对无效 draws 作最坏补齐，避免条件删失。**当前 `analyze()` 对 `valid` draws 做 NumPy 线性分位数，因此 `invalid_fraction≤1%` 只是数值门，不能消除“条件于有效 draw”的偏差。可新建版本把 10,000 个 planned draw 的区间改为经验逆 CDF 的 order-statistic quantiles，并把每个 invalid draw 对下界按 `−∞`、对上界按 `+∞` 补齐。设 `B=10,000`、`m` invalid、`v=B−m` 有序有效统计量 `x_(1:v)`、`alpha_C=.025`，冻结秩 `k_L=ceil(B alpha_C/2)=125`、`k_U=ceil(B(1−alpha_C/2))=9875`：

```text
L = x_(k_L−m)  if k_L>m, else −∞
U = x_(k_U)    if k_U≤v, else +∞
```

该区间包络任意有限值补齐后的对应 empirical order-statistic quantile；当 `m≤100` 两端秩仍可有限。若端点是无定义而非可用有限值的数值缺失，则只能记录弃权，不能宣称该补齐自动恢复统计 coverage。新版须把 `planned/valid/invalid/abstained` 全列出、保持 `invalid≤1%` 与半宽门、对新 order-statistic 约定重新校准；它只修复有限 bootstrap 分位数的删失问题，不修复 MBB 对 Markov 依赖、近零 log 曲率或 block-length hull 的 coverage 失配。图并列当前 valid-only 线性 quantile 与最坏补齐上下界，并标 invalid draw 的位置/数量及 coverage 仍未校准。

**C：可选的 paired log 投影界。**在独立 pilot 预先冻结严格正的四角中心 `p_i` 和符号 `s=(-,+,+,-)`，定义 `g_i=s_i/p_i`。若同一路径同时给四个 `mu_i` 均值盒 `[L_i,U_i]` 与投影 `g·mu` 的置信区间，则对 `d_i=max_{x∈{L_i,U_i}}[(x−p_i)/p_i−log(x/p_i)]`，Taylor 余项给

```text
chi(mu) in chi(p) + CI(g·mu) - g·p
             + [-sum_(s_i=+) d_i, sum_(s_i=-) d_i].
```

四个均值事件加一个投影事件共五个 simultaneous two-sided intervals；stationary alpha 扣完共同路径 TV 后每个 interval 的**双侧总尾概率**分 `(alpha_C−TV)/5`，如需单尾输入再各分一半。再与现有单调 log-box 相交只能收紧区间。它要求 `L_i>0`、pilot 与评分 split 独立（或额外计入选点不确定性）、且投影方差/Markov covariance 上界受审；失败时回退到 log-box 或 ABSTAIN。诊断图在同一 split 上并列 `log-box`、投影+余项、交集与 MBB 区间，并逐一标明五个事件的 alpha 和全量 denominator；任何一条 route 都仍需独立 coverage receipt。

**F：不必单独识别 `h` 和 `x` 才能保守过分量门。**在既定共同谱、共同 overlap、matched-`N_t`、可核验 `Z_32/Z_16` 和正 trace 条件下，若 `u_U<1` 且 `q≤q_U`，已有有限时比值关系给出同一 joint event 上 `0≤h+x≤S_U=(1+q_U)u_U/(1−u_U)`。仅用 `h,x≥0` 就推出各自 `h≤S_U`、`x≤S_U`；无需声称已经从数据中分别识别二者。`S_U` 是 loop-level 无量纲界，不能直接与 force-level 百分比门比较。先经四角和已审 signed/absolute stencil 传播成 `B_hx` 力单位上界；若 `B_hx/f_L≤1.0%`，则同一非负 joint bound 同时压住原 `h≤1.5%`、`x≤1.0%` 两个分量门。总 systematic 只加一次 `B_hx`，因为可直接界定联合 `h+x` 影响；不能再把同一上界复制后加成 `2B_hx`，也不能用 C lane 的有限时 Creutz proxy 区间认证 F 的 joint-fit bias。此结论不取消 `q_U`、谱/overlap、跨 Nt 配对映射或乘积集 alpha 账、参考力正下界与 source coverage。图文流：`matched Nt ratio -> u_U -> q_U conversion -> four-corner S_U -> B_hx/f_L force-level gate -> joint total budget counted once -> estimator-matched F bridge`，标明 joint alpha、`Nt=16/32` 配对分母和未识别状态。

### 2026-11-30 C invalid bootstrap draw 的最坏补齐 reader 与量化屏查

实现独立候选 helper [`c_lane_invalid_draw_completion.py`](c_lane_invalid_draw_completion.py)：使用全 planned `B` 的经验 inverse-CDF order ranks；下端把 `m` 个失败补为 `−∞`，所以取 `k_L−m` 个有效值；上端把失败补成 `+∞`，取有效值 rank `k_U`；若任一 rank 无有限观测就返回 unbounded 并 abstain。保持现有 invalid fraction `≤1%` 和 half-width `≤0.02` 数值门，并逐项返回 planned/valid/failed/abstained、rank、端点与显式文本流程。此 helper **没有接入冻结的 primary C reader/protocol**，等同于一个可审阅的候选 reader；无效值删失修正不证明 MBB 在真实链下有覆盖。

固定 synthetic 说明脚本 [`c_lane_invalid_draw_completion_diagnostic.py`](c_lane_invalid_draw_completion_diagnostic.py) 与图文报告 [`c_lane_invalid_draw_completion_20261130_v1/`](c_lane_invalid_draw_completion_20261130_v1/) 使用 seed `20261130`、`B=10,000` 个 `N(0,0.008²)` toy estimates 和嵌套随机 invalid masks。planned/valid/failed/abstained 分别为：`m=0: 10000/10000/0/0`；`m=50: 10000/9950/50/0`；`m=100: 10000/9900/100/1`（invalid 率恰为 1%，但保守区间 halfwidth `.02253` 超过 `.02`）；`m=125: 10000/9875/125/1`（lower order rank `125` 已被 `−∞` 占满，区间无有限下界，且 invalid 率也超门）。`m=50` 的 valid-only linear 区间 halfwidth `.01811`，最坏补齐后 `.01982`；报告图直接并列两条 interval。artifact hashes **4/4** 匹配。该模拟展示“条件于 valid”的旧分位数怎样低报半宽，不是 bootstrap coverage 试验或物理测量。

定向回归 **10 passed**：含无失败 ranks、1% completion ranks、下端无界、invalid/precision 两种独立拒绝及 malformed/nonfinite input。文字流：`planned B -> invalid m / valid v -> lower: ceil(B alpha/2)-m; upper: ceil(B(1-alpha/2)) -> invalid/precision gate -> MBB dependence coverage 另校准`。下一步须由独立统计审阅者批准 estimator/quantile convention，再以与开发集 seed 独立的 Markov/MBB calibration split 同时复核 valid-only 与 worst-completion、invalid fraction 和 `L={2,5,10}` hull；仅若它改变可接受的 coverage/precision 结果才更新 primary protocol。当前 synthetic 行和新 helper 都不更新真实 C lane summary，也不读取 loops/sealed bytes；C/F 继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 F-lane combined thermal/mixed 上界的 CPU converter

将理论依赖补充中的条件式实现为 [`f_lane_combined_hx_bound.py`](f_lane_combined_hx_bound.py)：在同一 joint positive-trace `N_t=16/32` event 已给出 `q≤q_U` 且 ratio 上界 `u_U<1` 时，计算 `S_U=(1+q_U)u_U/(1-u_U)` 并报告 `0≤h+x≤S_U`。helper 不会从这个 combined relation 声称识别 `h` 与 `x`；为兼容旧 consumer，它把 `S_U` 保守复制到 `h_upper` 与 `x_upper`，同时明示该字段展开对应 `2S_U` 预算。若预算不容许这项重复上界，正确动作是 abstain 或另建接受 joint `h+x` cell 的 reader，而不是把同一 Nt ratio 当成独立的 h/x 证据。超范围和浮点 bound overflow fail-closed。

定向测试 **12 passed**，覆盖公式、零 ratio、2 倍保守复制接入 absolute-force budget、共享上界 overflow、仅联合界可表示的 field-sum overflow、负/字符串/布尔/复数/非有限输入；文字流：`joint Nt ratio + q_U receipts -> S_U combined bound -> (h,x) each <=S_U or joint-budget reader -> force corners -> exact planned denominator/reviewer gate`。没有 `N_t=16/32` matrices、joint law、`q_U`、ratio coverage 或 source receipt，所以这只是可执行转换接口，不接入 primary force budget、不补生产 cells、不运行 GPU；F 继续 `GROUND_STATE_FORCE_UNCERTIFIED`，C/F=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 PR #6 final CPU regression after C/F/Optimize helpers

The three new helper families were run together in **49 focused tests passed**; the final complete PR #6 `python -m pytest -q tests` run passed **678 tests in 98.09 s**. `py_compile` on Optimize preflight, C invalid-draw helper/diagnostic, and F combined-hx helper passed; `git diff --check` passed. This regression confirms CPU import/integration and stated negative controls only. The helper reports still have no physical C/F measurements, calibration coverage, source receipts, or independent review; both Wilson lanes remain `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.


### 2026-11-30 F-lane joint `h+x` force propagation: preserve both component gates

The previous `combined_hx_upper_from_nt_ratio(...)` converter produces a conditional loop-level bound `S_U >= h+x`, but its compatibility output duplicated `S_U` into two legacy fields. A new CPU reducer, `propagate_absolute_force_budget_with_combined_hx(...)`, now consumes four stout-corner `q_U` values and four same-event `S_U` bounds directly. With nonnegative `h,x`, each of `h` and `x` is individually bounded by `S_U`; the force-unit envelope

```text
B_hx = sum_i log1p(S_U,i)
B_q  = sum_i log1p(q_U,i)
B_joint,i = log1p(q_U,i + S_U,i)
B_joint = sum_i B_joint,i <= B_q + B_hx
```

therefore checks the original `h` and `x` component limits separately using the same conservative `B_hx` bound. Since `x` has the tighter original 1% allowance, `B_hx/f_L <= 1%` suffices for both component gates. The total contamination ledger counts the joint `h+x` bound once (`B_q + B_hx`), then adds model and statistical terms. This avoids treating one joint receipt as two independent measured sectors while preserving the existing component budgets.

Synthetic text diagnostic (all values are assumptions, not Wilson data): take a positive force scale `f_L=0.73`, equal-corner `q_U=expm1(0.015*f_L/4)=0.00274125`, and `S_U=expm1(0.01*f_L/4)=0.00182667`. The reducer gives `B_q/f_L=1.50%`, `B_hx/f_L=1.00%` for each h/x gate, direct joint corner sum `B_joint/f_L≈2.4973%` (factorized envelope `2.50%`), model `1%`, statistical half-width `5%`, and total linear bound `8.5%`. Thus every numeric assumption gate passes in this one toy cell; the result still has `physical_score=null` and `NOT_CERTIFIED_REQUIRES_INDEPENDENT_RECEIPTS_AND_REVIEW`. The diagnostic flow is `q_U,S_U at four stout corners -> positive f_L -> B_q/B_hx/B_joint -> original h and x gates -> total budget counted once -> external coverage and source review`.

Tests cover direct-vs-factorized log bounds, four-corner shape, invalid finite/nonnegative inputs, rejection of legacy component-key substitution, and an extreme finite input where `q_U+S_U` overflows but `log1p(q_U+S_U)` remains finite. The helper is not yet wired into the frozen `force_summary_reader` schema-v3/evidence adapter; raw `N_t=16/32` matrices, matched joint coverage, `q_U`, `u_U`, ratio coverage, positive reference-force evidence, and estimator-matched ground-force bridge remain required. Do not use the synthetic cell as a measurement or close F/C lanes.

本轮 Wilson/Optimize 定向 CPU 回归 **75 passed**，PR #6 完整 CPU suite **688 passed in 100.77 s**；`git diff --check` 在最终 diff 核对中复跑。结果只支持这段 helper 的数值传播和负控，不能声称 source、覆盖或基态污染收据已经齐备。

### 2026-11-30 F-lane joint `h+x` schema-v4 reader/gate 接线

已把上一节独立的 [`propagate_absolute_force_budget_with_combined_hx`](force_budget.py) 接入 immutable-snapshot consumer 和 F evidence gate，同时保留 schema v3 的原分项路径。v4 严格输入包括共享的 force interval/reference/stat/model 元数据、两种 kernel 的 `q_corner_bounds[2][4]`，以及 primary spatial-stout 的 `h_plus_x_stout_corner_bounds[4]`；不伪造 identity 的 `h/x` 行。读取器先将 `q` 两行与同 snapshot GEVP upper corners 逐格对账，再对四个 stout corners 传播 `q_U` 与同事件 `S_U>=h+x`。它把 `B_hx` 同时送入原 thermal `1.5%` 与 mixed `1.0%` 分项门，严格要求两项展示值与 joint bound 一致；systematic total 则只核算 `B_q+B_hx+B_model`。v3 仍按 `B_q+B_h+B_x+B_model` 计算，并保留 identity comparison diagnostic。v4 不含 identity `h/x`，所以 reader 明示 stout-minus-identity 对照不可由该输入构造。

文字数据流：

```text
六路 immutable snapshots -> 同一 force-summary bytes/hash -> schema v3 或 v4 严格解析
  v3: q 两 kernel + h/x 两 kernel -> stout 四角分项传播 -> identity comparison diagnostic
  v4: q 两 kernel -> GEVP 8 角点核对；S_U>=h+x 只给 stout 四角
      -> B_hx 同时检查 h/x 原门 -> total 加一次 B_hx -> absolute stout-force gate
共同后续: force interval/reference + source/receipt gate -> 最高 draft，physical_score=null
```

新增完整 snapshot 正例、v4 角点形状负例、联合上界重复计费负例，以及 `joint_hx_force_bound` 与展示门限不一致负例；v3 reader/gate 回归也保留。Wilson evidence adapter + force-budget 定向回归 **49 passed**，其中 evidence adapter 文件 **22 passed**；PR #6 全仓 CPU suite **691 passed in 100.82 s**；`git diff --check` 通过。诊断与 schema 输入完全同源并带 source/analysis SHA-256，但合成 snapshot 只证明接口和会计逻辑。

这项接线不生成 `S_U` 的物理来源或覆盖：仍需同一 joint positive-trace 事件的 matched-`N_t=16/32` ratio、同事件 `q_U`、比例上界 `u_U<1` 的 simultaneous coverage/source receipt，并通过 estimator-matched ground-force bridge；正 reference-force 下界及模型/统计预算也须由独立 calibration bytes 支持。不得把 v4 parser pass 当成谱/热污染 pass；未读取 production/sealed inputs、未运行 GPU/QUDA。F=`GROUND_STATE_FORCE_UNCERTIFIED`，Wilson C/F=`NOT_READY/UNCERTIFIED`，`physical_score=null`，本 TODO 保留。

### 2026-11-30 gpt-6.2-sol 理论复核：C 投影与 F 的独立交叉检查

**C finite-T Creutz primary 不变。** 一个可选的低方差诊断是事前冻结正 pilot `p_i`，令 `g_i=s_i/p_i`、`s=(-,+,+,-)`、`c=g·p=Σs_i=0`。对共同配置的四角值 `W`，用有界标量投影 `g·W−c` 的同路径 Markov 上界；第六个 simultaneous event 给其二阶矩/方差上界 `U₂`，再配合 Taylor 余项把线性投影区间转成 `χ=Σs_i log μ_i` 区间，与原始正均值 `log-box` 相交。六个事件共享同一完整路径时只扣一次 initial-TV，再分配 `(alpha_C-TV)/6`。图应并列 log-box、投影+余项、交集和既定 MBB hull，展示 common-mode cancellation、near-zero loop、不能取 log 与完整 invalid/abstained denominator。若 pilot 与 score split 不独立、投影不由同源 IDs 产生、`U₂` 没有覆盖证明，或角点下界非正，投影路弃权；它不能替代 `L={2,5,10}` MBB coverage calibration，也不改变 `(R,T)=(2,5)` 主点和 `.02` 精度门。

**F ground-state static force 保持独立 estimand。** positive trace 且同一四角/同一 kernel 具有 `G₀(R,T)=A₀(R)e^(−U₀(R)T)` 时，signed stencil 的振幅严格消去，`χ(G₀)=U₀(3)−U₀(2)`。若同一 estimator 的有限-T corner contamination 已有 simultaneous 上界 `d_i≤log(1+q_U,i)−log(1−u_U,i)`，则 Creutz proxy 与 ground-force 的差落在 signed rectangle `[-b25−b36, b26+b35]`；一个已覆盖的有限-T interval 可据此给 ground-force 的保守 cross-check interval。这个 route 是 F estimator 的独立交叉检查，不把 finite-T Creutz lane 改成基态力，也不自动认证 nonlinear joint-fit 的 bias。要做 CPU negative controls：`A₀` 随 `T` 改变、错 stencil、不同 kernel/trace normalization、非正/近零 corner、不同 `N_t` 错配；同图并列有限-T 区间、污染扩展区间、joint-fit 区间和预算余量。缺同 estimator 污染 coverage、正参考力或 `N_t=16/32` joint receipt 时仍 `GROUND_STATE_FORCE_UNCERTIFIED`。

这两个理论候选均不制造 raw loop、matched-`N_t` matrices、谱/overlap/thermal receipt 或 MBB coverage。下一执行者先复核同配置路径和 `s=(-,+,+,-)` 符号，再仅用公开 synthetic arrays 做解析恒等式与负控；输出图或上面的文字 flow，并列 planned/valid/failed/abstained。当前 Wilson C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 PR #6 最终 CPU 回归汇总（含 D11 sub-ulp 负控）

本轮纳入 D11 sub-ulp 回归后，Wilson evidence/force + D11 定向集 **86 passed**，D11 两测试文件 **37 passed**，PR #6 全仓 CPU suite **696 passed in 102.52 s**，`git diff --check` 通过；完整来源和具体新增 case 见 Optimize TODO 的同日汇总与 D11 audit v2。本验证只覆盖软件/CPU 数值边界；C 仍缺真实四角 loop 与 MBB coverage，F 仍缺 matched-`N_t=16/32` 谱/污染及正参考力 receipt。Wilson 的 `physical_measurement_denominator` 未增加，C/F 维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-30 C 同路径 U2 事件包含与 pilot 数值范围修正

理论复核补上同一路径随机 `U2` 可用于投影半径的依据。对独立冻结的 `p_i>0`、`g_i=s_i/p_i`、固定 (f=gcdot W)，stationary variance (V_fle E_pi f^2)。若同路径第六事件给出 (E_pi f^2le U_2)，而 corrected Paulin Bernstein 反演半径 (b(V)) 对方差上界单调，则

```text
{|f_bar-E f| > b(U2), V_f<=U2}
    subset {|f_bar-E f| > b(V_f)}.
```

因此不要求投影均值与 `U2` 独立；要求它们来自同一 immutable saved path、同一固定 pilot 与相同 block IDs，并把 `U2` 自身覆盖作为独立 family event 计入。四个 loop mean、投影均值、`U2` 六事件共享路径后只扣一次完整路径 `TV`，各用 `(alpha_C-TV)/6` 双侧总尾概率。`U2` 事件可用固定 `f^2` support 的 corrected Eq. (3.25) 上界构造；当前实现由 [`c_lane_projection_taylor.py`](c_lane_projection_taylor.py) 的 `markov_projection_summary_from_moments(...)` 计算 `f` support、`U2` 半径/上界和以 `U2` 替代方差的投影区间。这里用的是已知方差上界的普通 Bernstein 不等式加事件包含，不声称是 self-normalized inequality。来源：[Paulin 修订版 arXiv v5，Theorem 3.11 Eq. (3.25)、Proposition 3.15 Eq. (3.29)](https://arxiv.org/html/1212.2015v5)。

**数值 fail-closed 修复。**旧 helper 在合法但 subnormal 的正 pilot `p=[5e-324]*4` 上使 `g=s/p` 溢出，仍返回 `CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION`，投影区间为 `[NaN,NaN]`。现把 `g·p=Σs_i=0` 按代数恒等式置零，并在 `g`、Taylor 余项或导出 interval 非有限时返回 `ABSTAIN_PILOT_NUMERIC_RANGE`。若 moment route 的输入违反有限样本必需条件 `mean(f²) >= mean(f)²`（容许约 `16 eps` 的舍入 slack），则返回 `ABSTAIN_PROJECTED_MOMENT_INCONSISTENT`；若 sample moment 超出由 `f` support 导出的范围则独立弃权。不设任意物理 pilot 下限：普通浮点无法表示有效投影时才弃权，合理有限 pilot 继续由 support/区间宽度反映保守性。

v3 图文/文本报告 [`c_lane_projection_taylor_20261130_v3/README.md`](c_lane_projection_taylor_20261130_v3/README.md) 并列 `log-box`、projection+Taylor、交集、同路径 U2 route 以及 pilot/path/正均值/moment 一致性负控。假设 `n=1,000,000`、`gamma_ps=1`、每事件双侧 alpha `.004` 的构造 moment cell 得 `E[f²]` 上界 `1.1403125`、投影半径 `.00998524`，但这只是固定支持下的 CPU 算术演示。八个情景 P/V/F/A=`8/3/0/5`；真实 C source denominator=`1/0/0/1`。定向 Optimize+Wilson CPU 测试 **32 passed**（含 subnormal pilot、same-path U2 事件及不可能二阶矩拒绝）。

边界：helper 只从 caller summaries 推半径，hash-shaped path labels 不认证数组/ID；真实 `gamma_ps`、初态 TV、loop support、pilot 来源、同路径 block 对齐、U2 source/coverage、独立 reviewer 和 MBB `L={2,5,10}` coverage calibration 仍需分别收据化。`(R,T)=(2,5)` finite-T Creutz primary、`.02` precision gate、`physical_score=null` 和 sealed-data 状态不变。

### 2026-11-30 F ground-force cross-check 的 joint-fit 对照与覆盖预算

F cross-check 明确将 `u_U` 定义为 matched 正 trace relation 下**合并 thermal/mixed remainder `H/D`** 的上界，而不是只限某个 thermal 子项。由 `D_N=G_0(1+q)+H_N` 且 `u=H/D`，有

```text
D/G_0 = (1+q)/(1-u),
0 <= log(D/G_0) <= log(1+q_U)-log(1-u_U) = b.
```

在同 kernel、同 `ReTr(U)/3` 归一化、同 saved path、同 estimator、四角顺序 `(W25,W26,W35,W36)` 与 matched `N_t=(16,32)` 下，有限-T stencil `(-,+,+,-)` 的污染矩形是 `[-b25-b36, b26+b35]`；finite-T interval `[L,U]` 扩成 ground-force cross-check `[L-b26-b35, U+b25+b36]`。要覆盖 ground-force，保守失败预算为 `alpha_finiteT + alpha_contamination`；这两个 receipt 即使共享路径也不可假设独立。与 joint-fit 区间的重叠当前只是描述性检查；若未来把两个区间求交作为确认性声明，还须计 `alpha_joint_fit`，并在既定 F 家族 `.025` 内事前分配，不得借用 C 的 `.025`。

[`f_lane_ground_force_crosscheck_20261130_v2/README.md`](f_lane_ground_force_crosscheck_20261130_v2/README.md) 现在表列 finite-T point、signed contamination rectangle、扩展区间及单独声明的 toy joint-fit interval `[.128,.132]`。正谱 toy interval `[.124384,.135615]` 与 joint-fit toy interval 重叠；改变一个 ground-state `A_0(R,T)` 的负控给 `[.148803,.150803]`，不再重叠；错 stencil、混 kernel、非正 corner、subnormal corner 配上不含 point 的有限-T interval 均弃权。budget 数字仍是示例假设：`f_L=.73`、10% total、5% statistical、1% model、1% other，signed rectangle 留余量 `.0170848`。诊断不含拟合器输出或实际 alpha，不能认证任一生产门。

文字数据流：`同源正 trace Nt16/32 + q_U + combined H/D u_U -> finite-T interval + contamination event -> signed rectangle -> cross-check interval -> 与独立 joint-fit interval 仅作描述性比对 -> alpha ledger / force budget / source review`。六个构造情景 P/V/F/A=`6/2/0/4`；真实 F denominator=`1/0/0/1`。定向 Optimize+Wilson CPU 测试 **31 passed**，此处没有提高 source coverage。

下一执行者：若获准且身份可验的 raw snapshot 出现，先生成同 estimator 的四角 loop path、matched-`N_t=16/32` paired/independent-chain schema、`q_U` 与 combined `H/D` simultaneous intervals 和正 force lower bound；之后只按事前 alpha/error ledger 派生 cross-check，并同时附原始 nonlinear joint-fit interval、统计/污染预算余量及完整 P/V/F/A。之前的 toy joint-fit interval不可复用为测量。C/F 保持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-11-30 PR #6 C/F 修正与整库回归收口

C lane 新增 moment 一致性守门：若输入违反 `mean(f²)>=mean(f)^2`，返回 `ABSTAIN_PROJECTED_MOMENT_INCONSISTENT`，并将六个摘要事件记为 P/V/F/A=`6/0/0/6`；v3 表同时保留 subnormal pilot 负控、same-path U2 事件包含路线和所有 source/artifact hashes。F lane 的 `u_U` 明确为 combined `H/D`，joint-fit 对照仍是描述性重叠；若把区间交集升级为确认性检验，须额外计入 `alpha_joint_fit`。D06 numerical-error per-arm contrast margin 更新和边界 null 见 Optimize TODO。

验证：D06/C/F 定向 CPU tests **32 passed**；PR #6 全仓 **728 passed in 101.50 s**；三份当前诊断（D06 v2、C v3、F v2）分别 source hashes `4/4,3/3,3/3`、artifact hashes 均 `4/4`；`py_compile` 与 `git diff --check` 通过。文字数据流仍为 `same saved path + independently receipted gap/TV -> fixed six-event Markov family -> C interval / finite-T-to-ground contamination interval -> independent coverage and source review -> otherwise ABSTAIN`。仅 CPU 方法和失败路径得到验证：C/F 物理 denominator 未增加，C/F=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

**下一位 Wilson agent：**不要重复本轮 toy。待获准 raw snapshot 出现后，为 C 核对同路径四角 loop support、normalized trace、independent pilot、`gamma_ps`/initial TV 与 MBB `L={2,5,10}` coverage；为 F 核对 matched `N_t=16/32` estimator、共同正谱、`q_U` 和包含 thermal/mixed 的 `u_U=H/D` 同时界、正 force 下界及分 lane alpha/error budget。每个来源须绑定 config IDs、source bytes 与 reader hashes；缺项按物理分母弃权。不要把 C 的 alpha 借给 F，不把两个 estimand 合并，也不读取 sealed inputs 或启动未授权 GPU/QUDA。

### 2026-11-30 C invalid-draw worst-completion 的 AR(1)+MBB 覆盖筛查

为检查“把无效 draw 以 `-∞/+∞` 纳入 planned order ranks”能否改善实际的 Markov-bootstrap 区间，新增 CPU 脚本 [`c_lane_invalid_completion_mbb_pilot.py`](c_lane_invalid_completion_mbb_pilot.py) 和定向测试 [`tests/test_wilson_c_lane_invalid_completion_mbb_pilot.py`](../../tests/test_wilson_c_lane_invalid_completion_mbb_pilot.py)。冻结筛查合同为：两个四特征 Gaussian AR(1) strata（常规 loop mean、近零 loop mean），每 strata 120 个独立外层 panel、`n=64`、burn-in 500、每 panel/block length 10,000 circular-MBB draws，`L={2,5,10}`，`alpha=.025`、invalid gate `1%`、hull half-width gate `.02`；另在有效 draw 内按数值无关的嵌套随机 mask 注入 `0/.5/1/1.25%` 失败。对 valid-only linear quantiles 与 worst-completion order interval 使用同一组 MBB draws 和同一组失效位置。结果与图文在 [`c_lane_invalid_completion_mbb_pilot_20261130_v1/README.md`](c_lane_invalid_completion_mbb_pilot_20261130_v1/README.md)；完整 `panel_results.csv`、逐 `L` 的 `blocklength_results.csv`、逐 cell 的 `scenario_summary.csv`、协议及 SHA-256 清单同目录。

合成常规层 `regular_gaussian_ar1` 无注入时两法完全相同：hull 只有 `110/120=91.7%` 覆盖，Wilson Monte Carlo 95% 区间 `[85.3%,95.4%]`，发出率 `120/120`。逐 `L=2/5/10` 的 valid-only 覆盖分别为 `104/120=86.7%`、`109/120=90.8%`、`107/120=89.2%`。因此当前 small-`L` percentile MBB hull 在此合成 AR(1) 层明显低于名义 `97.5%`；图的水平虚线是 nominal line，误差条是外层覆盖率的 Wilson Monte Carlo 区间，不是观测物理量误差。

在常规层注入 `1%` draw failure 后，valid-only 仍为 `110/120=91.7%`，而 worst-completion hull 为 `117/120=97.5%`，对应的 Wilson Monte Carlo 95% 区间为 `[92.9%,99.1%]`；逐 `L=2/5/10` 最坏完成覆盖为 `115/120,117/120,115/120`。这是有希望但精度不足的 screening 结果：该 Monte Carlo 区间很宽，不能证明达到 97.5% coverage。注入提高到 `1.25%` 时，两种方法均按 `>1%` invalid gate 对 `120/120` panels 弃权。它也没有解决无失效时的 undercoverage，所以 helper 只能补 planned-rank finite-draw censoring，不能替代独立 MBB calibration。

近零层 `near_zero_gaussian_ar1` 的原始 panel mean 在 `24/120` 个 panel 非正，记 failed；其余 `96/120` 个 source-valid panels 的自然 log-invalid draw 比例合并为 `8.987%` 左右，超过 `1%` gate，因此两种方法在全部注入水平都得到 `P/V/F/A=120/0/24/96`，无区间发出、无可计算 coverage。图中该 strata 的 coverage 面板为空，表示 **0 个 interval emitted**；右侧 yield 面板为零。这个 abstention 是正确 fail-closed 行为，不应通过删掉自然 invalid draws 恢复表面精度。

图和文字数据流：`独立 AR(1) 四角 panel -> 同一 circular MBB L=2/5/10 -> 对同一 planned draws 加嵌套的独立失效 mask -> valid-only quantile / worst-completion order interval -> per-L invalid+precision gates -> L hull -> 每个 DGP×failure rate×method 的 P/V/F/A + conditional coverage + yield`。诊断只用 synthetic Gaussian chain，没有 Wilson raw loop、sealed/confirmation split、GPU/QUDA 或真实 updater；120 panel/stratum 的 MC 误差仍大，且没有 heavy-tail、非 AR(1) 链、变 block-length 或 estimator/source variation。它不改变 C primary `(R,T)=(2,5)`、`L={2,5,10}`、`.02` precision gate，不改变任何 F ground-state force 路径。

`python -m tasks.wilson_loop.c_lane_invalid_completion_mbb_pilot` 已完成并写入版本目录；定向 CPU tests **4 passed**；产物 hashes `8/8`、源码 hashes `3/3` 逐项复核。已有 2026-11-25 coverage stress 覆盖 2,400 个 lognormal AR(1) datasets、`L=20/30` 延长、HAC/stationary-bootstrap 对照及 finite-dependence DGP；因此不要再重复相同 generator、holdout、seed 或普通 block-length sweep。本轮只新增 invalid-draw censoring 机制的 pilot，且没有让当前 worst-completion 候选通过校准：1% 注入 cell 的 empirical coverage 虽为 `117/120`，其 Wilson 95% Monte Carlo 下限 `92.9%` 仍低于名义 `97.5%`；无 invalid 的 undercoverage 也未改善。后续如要把候选接入 reader，先等 owner/reviewer 审阅的独立 calibration package；绑定同一 source snapshot、split/config IDs、planned/valid/failed/abstained 和失效原因，独立于 D0–99 development 且不接触 sealed/confirmation。事前冻结 `L={2,5,10}`、invalid/width gates 和 coverage 判决规则；至少要求每个预设 stress cell 的外层 coverage Monte Carlo 下界达到名义 `97.5%`，否则保留 `ABSTAIN`。近零层自然 invalid 超 1% 时仍弃权；只有不同且经过覆盖验证的 estimator 能处理该区域时才重开该门，不以删除 invalid draws 换取发出率。C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。


### 2026-11-30 新增 `16^4, beta=6.0` 纯规范文献线索：仍无 raw source package

本轮补查到 [Yamamoto, Suganuma, Iida, arXiv:0806.3554](https://arxiv.org/abs/0806.3554) 的方法元数据：quenched SU(3)、standard isotropic plaquette、`beta=6.0`、periodic `16^4`、10,000 sweeps thermalization、每保存配置间隔 500 sweeps；表中配置数随 valence `kappa` 为 300 或 1,000。它是对 Wilson C 几何/纯规范作用量的候选来源线索；论文没有链接 per-configuration gauge bytes、trajectory IDs/checksums，也不含本合同的 stout `(R,T)=(2,5)` 四角 time series。公开[JLDG目录](https://www.jldg.org/ildg-data/index.html)与[DESY shared-data列表](https://www.desy.de/user/projects/Lattice/SharedData.html)仍未呈现可直接捕获的匹配 byte package。

该文献**不能闭合 F**：它没有 matched `N_t=32` 的 raw 3x3 bare-basis matrices、共同正谱/overlap、combined `H/D` thermal+mixed receipts、estimator-matched ground-force interval 或 positive reference-force lower bound。也不能从论文均值/图像还原依赖样本、替代独立 coverage，或证明与既定 stout kernel 相同。文字流：`论文参数元数据 -> geometry/action 与 C 候选相符 -> byte-level gauge path/IDs/hash 未找到 -> C source gate=1/0/0/1；F 再缺 Nt32 与谱/污染 receipts -> F source gate=1/0/0/1 -> ABSTAIN`。本轮只查公开页面、没有下载或读取 gauge/loop bytes；Wilson C/F 物理分母不变，C/F=`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 新增同时覆盖 `N_t=16,32` 的 quenched `beta=6.0` metadata 候选

补查 [Gongyo, Iritani, Suganuma, arXiv:1301.2646](https://arxiv.org/html/1301.2646)：论文写明 standard plaquette action、quenched SU(3)，`16^4` 上 `beta=5.7,5.8,6.0`，`32^4` 上 `beta=5.8,6.0`；每 10,000 sweeps 热化后每 500 sweeps 测量，`beta=6.0` 每个体积分别准备 50 个与 20 个配置。它比只有 `16^4` 的旧线索多覆盖 `N_t=32`，因此可作为 Wilson F 寻找 matched-volume source 的候选；但论文测的是 MA-gauge gluon propagator，并未给出 per-configuration gauge-link bytes、配置/trajectory IDs、checksums、C lane stout 四角 loop time series 或 F 的 raw `3x3` basis matrices。不同体积也没有可凭表格行号构造的逐配置配对。故这仍只是参数元数据，不能替代 F 的共同正谱、`H/D` 污染与 force-level coverage receipts，亦不改变 C/F `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

文字诊断：`16^4+32^4 / quenched / beta=6.0 metadata 命中 -> 每体积配置数与保存间隔可见 -> 找不到 raw links、IDs、hashes 或 target loop/matrix arrays -> 不假配对、不复原图值 -> C/F source gates 不变，ABSTAIN`。本轮只读 arXiv HTML，未下载或读取配置/测量数据。

### 2026-11-30 F-lane `16^3 x 32` β=6 历史配置线索的来源交叉核查

发现一个几何上比 `16^4/32^4` 更合适、但目前仍不可消费的 `N_t=32` 候选。[DESY Shared Lattices](https://www.desy.de/user/projects/Lattice/SharedData.html) 的 quenched 清单称曾共享 `16^3 x 32, beta=6.0, 149 configurations, from Kogut et al`；该页自述这只是历史共享列表，数据“might be available”，不是下载目录。[Davies et al., hep-lat/9802024, Table I](https://arxiv.org/pdf/hep-lat/9802024#page=20) 列出 `β=6.0, 16^3×32, 149` 个 configurations、`8×4` sources 和 `Kogut et al`；正文说明计算所用 configurations 由标准未改良 Wilson plaquette action 生成，并感谢 Kogut 等人提供配置（[原文](https://arxiv.org/pdf/hep-lat/9802024#page=5)）。这与 DESY 条目在几何、耦合、计数及提供者标签上相符，但论文编号不是旧稿所写的 `hep-lat/9703010`（该编号实际是 Davies 等人的 α_s 研究），且现有材料仍不能证明两条记录对应同一份 bytes。公开文献因此支持这个候选的 `N_s=16, N_t=32, β=6, n_f=0` 与 Wilson-plaquette 元数据，不提供配置身份收据。

边界也更清楚了：前一节的 [arXiv:1301.2646](https://arxiv.org/html/1301.2646#S3) 所报 β=6 数据是 `16^4` 和 `32^4`，后者同时改变空间范围；它**不能**充当本合同要求的固定 `N_s=(16,16,16)` 的 `N_t=32` 热污染支路。F 所需的几何组合应为 `16^3 x 16` 加 `16^3 x 32`。跨 `N_t` 的“matched”在后续 reader 中必须由相同空间几何、Wilson gauge action、β、边界条件、loop/kernel/normalization 等定义；除非配置身份确实相同且可证，不得从表格行号或配置数量构造逐配置配对。独立 ensemble 的协方差/重采样规则也要按实际来源单独冻结。

本轮公开目录核查还发现：JLDG facet 对精确 `16/16/16/16` 与 `32/32/32/32` 返回空列表；`16/16/16/32` 有 61 条记录，但都为 `N_f=2` 或 `2+1`，其中 β=6 项为 QCDSF tree-level Symanzik；附加 `N_f=0` 与 plaquette-action/β=6 过滤返回零条。这只是当前 JLDG/LDG facet 的覆盖结果，不代表全球没有可用数据。旧 DESY ILDG CGI 当前返回 invalid action，NERSC Gauge Connection 当前主机 DNS 不可解析；没有登录、下载或联系作者。

文字诊断：`DESY historical entry + hep-lat/9802024 Table I -> 16^3x32 / beta6 / nf0 / Wilson-plaquette metadata hit -> compatible F geometry candidate -> no per-config IDs, trajectory/update spacing, checksums, raw URL, boundary receipt or C_ij bytes -> raw F-source gate P/V/F/A=1/0/0/1 -> no fit/bootstrap -> F=GROUND_STATE_FORCE_UNCERTIFIED`。候选库存可读作：`metadata-compatible Nt32=1; geometry-confounded Nt32=1 (32^4); current JLDG exact Nt32=61 but 61/61 action/flavor-incompatible; verified raw byte package=0`。这些是目录/论文条目计数，不是物理测量样本数；production denominator 不增加。

**下一执行者：**优先只读追踪 hep-lat/9802024 Table I / DESY 的 149-config Kogut package 是否有公开、可下载且带文件清单的副本；如果线索只能依赖旧页面中的联系人，不发信，也不把“历史共享”当当前下载授权。并行核对 `N_t=16` 来源的同 action/β/`N_s=16`、周期边界与 raw-byte identity。找到 bytes 后先锁定两个 ensemble 的实际重叠/独立关系和 source SHA-256，再按已冻结方案导出四个 stout corners 的完整 `3x3 C_ij(R,T)`、`R=2,3,T=3..7`；严格按适用的 paired 或 independent-stream resampling/协方差路径分析，不以相同 `N_cfg` 假设配对。仍须单独生成共同正谱、`q_U`、combined `H/D` 的同时污染界、正 reference-force 下界及统计/模型预算 receipts。若 package 不可公开取得或任一 source/BC 字段无法核验，停止数据门并保留 `P/V/F/A=1/0/0/1`；不重跑合成扫描，不改 `N_t=16/32` 几何要求，C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 F-lane 识别到 OSU-Q60a 历史 archive ID

又找到一个 `N_s=16,N_t=32,β=6.0` 的 quenched Wilson 元数据候选：[Chiu & Hsieh, hep-lat/0305016](https://arxiv.org/abs/hep-lat/0305016) §2 写明其从旧 Gauge Connection 仓库取回 `OSU-Q60a` 的前 100 个 gauge configurations；该文摘要与 §2 均说明 Wilson gauge action、`β=6.0`、`16^3×32`。文中脚注将 ensemble 的产生归于 G. Kilcup、D. Pekurovsky、L. Venkataraman。另一篇独立论文 [Becirevic et al., Phys. Lett. B 611 (2005)](https://doi.org/10.1016/j.physletb.2004.07.053) 报告从 Gauge Connection 使用同一 `OSU Q60a` 标签下的前 80 个配置，给出 `β=6.0`、`V=16^3×32`。这些相互吻合的引用增强了“确有该 named ensemble”的元数据可信度，但不是原始文件清单或 bytes 的核验。

与上一节的 Kogut/149-config 条目相比，这是**第二个历史来源线索**，不能先验合并为同一 ensemble 或独立 ensemble。`OSU-Q60a` 的 80/100-config 论文可能描述同一存档数据集的不同读取子集，但现无逐配置 ID、trajectory/update 数、archive manifest 或 checksum，故连首批 80 是否逐字节包含于首批 100 也没有在本任务中验证。不能从名称、样本数或论文重复引用推断逐配置配对。

历史 archive endpoint 是论文里的 `http://qcd.nersc.gov/`；本机当前无法解析该旧主机，且没有获得该 archive 的 manifest 或逐文件边界条件 receipt。因此候选清单更新为：`explicitly compatible Nt32 candidate families=3 (Kogut/149; OSU-Q60a/80-or-100; Kilcup producer/221, with later 220-config uses; cross-family identity unresolved); additional Nt32 leads=2 (Bielefeld/500, gauge action unspecified; Zenodo ens_004_selected, Wilson-plaquette metadata and ten selected files, but no ordered-chain/BC identity); geometry-confounded Nt32=1 (32^4); exact JLDG Nt32 records=61, all action/flavor-incompatible; current-host fully verified raw packages=0; per-file periodic-boundary receipts=0`。这些是文献/目录记录，不是独立 ensemble 数或生产样本数；不得把不同论文的 80/100/149/220/221/500 相加作 `N_cfg`。Zenodo 的有限 Range 检查只提升了一个可公开取得的 Nt32 **selected-data lead**，不能把它升级为统计上可用的 Markov chain 或 production denominator。

文本诊断：

```text
hep-lat/0305016 §2 + [18]
  -> archive name OSU-Q60a / first 100 / producers identified
  -> quenched Wilson, beta=6.0, 16^3x32 metadata pass
  -> independent paper mentions first 80; overlap with 100 unverified
  -> no current raw URL, manifest, per-config IDs, checksums, or BC receipt
  -> compare with Kogut/149 lead, but do not merge or pair from counts
  -> raw F-source gate P/V/F/A=1/0/0/1
  -> no 3x3 matrix read, no fit, F=GROUND_STATE_FORCE_UNCERTIFIED
```

**下一执行者：**先用只读、公开渠道追踪 `OSU-Q60a` 的 exact archive label、原始生成论文和可能的公开 mirror；明确记录每个 URL 的可访问状态及是否有 manifest / IDs / checksums / BC。再追踪同 `N_s=16,β=6.0`、Wilson plaquette 的 `N_t=16` quenched package，并核对 periodic BC 和 action normalization。若 OSU-Q60a 与 Kogut/149 有共同 config IDs，按可证 identity 设计跨来源去重与 paired bootstrap；否则依 source metadata 冻结 independent-stream covariance；若身份关系仍未知，报告两套来源敏感性结果或弃权，不做隐式配对。任何 bytes 获得前继续不启动 C/F measurement；拿到 bytes 后先独立校验 reader、hash 和时间/方向 convention，再导出四角 `3x3 C_ij`、共同正谱、`q_U`、含 thermal+mixed 的 `u_U=H/D` 同时界、正 reference-force 下界和 lane-specific error budget。所有图或文本流程须同时列 planned/valid/failed/abstained 与 source receipts；raw source gate 未通过时分母仍为 `1/0/0/1`，C/F 不升级。

### 2026-12-01 OSU-Q60a 生成论文给出 quenched β=6.00 配置数

追到候选生产组的原始公开论文：[Kilcup, Pekurovsky & Venkataraman, arXiv:hep-lat/9609006](https://arxiv.org/abs/hep-lat/9609006)。其 §2 表 2 将 continuum-extrapolation 的 quenched `β=6.00` 行列为 `16^3×32`、`N_config=221`、staggered valence `m_q=0.01..0.04`；§2 另说明该研究的 correlator 计算使用空间和时间周期边界，并在时间方向复制格点。它支持一个与 F 所需空间几何、时间长度、β 和 quenched flavor 相符的 Kilcup-group **producer metadata** 候选，也补齐了 OSU-Q60a 文献取回 80/100 子集之外的 published count。该论文没有写明此行的 gauge action；Wilson gauge-action 元数据来自后来明确标注 `OSU-Q60a` 的 Chiu–Hsieh 论文，二者之间仍无 per-config ID / checksum 可作 byte-level 等同证明。

这条记录不证明该 221-config ensemble 就是后续论文从 Gauge Connection 读取的 `OSU-Q60a`：原论文没有使用该 archive label，也未列出逐配置 ID、trajectory/update 序号、文件校验和；时间复制是该项 correlator 分析步骤，论文级周期边界说明也不能代替原始 gauge-file header 的 BC receipt。并且该论文分析的是 `B_K` staggered matrix elements，不是当前 F estimator 所需 Wilson-loop basis 的 `3×3 C_ij`、stout kernel、共同正谱或 static-force 数据。故只能形成“Kilcup β6 / 16³×32 / 221”第三条书目记录，与 OSU-Q60a 80/100 及 Kogut/149 的 identity 关系均保持 unresolved。

新增文本诊断：

```text
hep-lat/9609006 Table 2 -> quenched beta=6.00 / 16^3x32 / 221 metadata
  -> same producer group as the later OSU-Q60a archive citation
  -> Wilson gauge action is supported by the later OSU-Q60a paper, not this table
  -> archive-label / config-ID / checksum equivalence not shown
  -> periodic BC appears as analysis setup, not a captured per-file receipt
  -> 221 is not additive to the later 80/100 reads
  -> no Wilson-loop 3x3 C_ij or F spectrum/contamination arrays
  -> F raw-source gate remains P/V/F/A=1/0/0/1; no fit; UNCERTIFIED
```

接手时应将原论文的 `N_config=221` 作为待核对的 ensemble 总数候选，而不是声称 archive 当前包含 221 个可下载文件。若以后可在已有授权通道取得 manifest，先用 configuration sequence IDs 与 80/100 引用作集合关系核验，并检查是否确为同一生成算法、边界和更新间隔；身份未闭合前仍按不同来源情景做敏感性或 abstain。历史 NERSC 文档还说明当时 Gauge Connection 可按 ensemble file catalog 批量下载，但其流程使用登录 token/注册账号；当前 `qcd.nersc.gov` 对网页工具不可访问，本机 DNS 也失败。本任务没有注册账户、使用凭据或发信；不得把历史 API 说明当作现今服务可用性或数据授权证明。

### 2026-12-01 Bali–Schilling β=6、16⁴ 静态力文献参照

为补充“正 reference-force 是否有独立量级参照”这一边界，复核了 [Bali & Schilling, Phys. Rev. D 46, 2636 (1992)](https://doi.org/10.1103/PhysRevD.46.2636) 原文。摘要明确是标准 Wilson action 的纯 SU(3) 研究；表 I 给出 `β=6.0, 16⁴`、1,000 热化 sweep、36,000 总 sweep、140 次测量，表 IV 给 on-axis `aV(2)=0.5962(27)` 与 `aV(3)=0.6978(32)`。因此按本任务的 `R_mid=2.5` stencil，公开点值可转换为 `a_s a_t F = aV(3)-aV(2)=0.1016`（各向同性 `a_s=a_t=a`）。同表 overlap 为 `C(2)=0.900(8)`、`C(3)=0.874(9)`，但这不等于本任务三裸算符的 overlap 收据。

若暂把两个括号误差当作边际标准误，则不知协方差时差值误差的标准差上界为其和 `0.0059`。只有再假设该数是**真实**标准差上界，单侧 Cantelli 95% 的条件性下端才是 `0.1016 - sqrt(19)*0.0059 ≈ 0.0759`。论文报告的是估计误差，没给足以认证这个 SD 上界的原始 joint draws 或 R=2/3 协方差；因此 `0.0759` 只是一条标明假设的 sanity screen，不是 reference-force gate receipt，也不能写入 `f_L` 或误差预算。

这条线索对 F 有限的用途是**独立文献量级对照**：`16⁴/β=6/纯规范 Wilson` 与目标 `N_s=16,N_t=16` 的几何、action 元数据相符，且给了同 stencil 两点势值。边界是：论文没有 per-configuration bytes/IDs/checksums、边界条件 file receipt、raw Wilson loops 或统计 covariance；它的时间片 local smoothing 不等于当前 stout/APE bare basis。论文的扩展体积是 `32⁴`，不是合同要求固定 `N_s=16` 的 `16³×32`，故不能用来关闭 matched-`N_t=32` thermal/mixed-sector gate。它对 Lane C 也只给 potential fit，不提供 primary `χ(R=2,T=5)` 所需四个 finite-T loop means。

文字诊断：

```text
Bali–Schilling 16^4, beta=6, Wilson pure gauge
  -> Table IV: aV(2)=0.5962(27), aV(3)=0.6978(32)
  -> midpoint stencil gives literature point a_s*a_t*F=0.1016
  -> unknown joint covariance; Cantelli lower ~0.0759 only if reported SEs bound true SD
  -> no raw IDs/bytes/covariance/BC receipt; Nt32 comparator is 32^4, not 16^3x32
  -> use only as independent literature sanity comparator, not certified f_L or contamination bound
  -> C/F source gates unchanged; C/F=NOT_READY/UNCERTIFIED, F=GROUND_STATE_FORCE_UNCERTIFIED
```

该发现不替代 C 的同配置四 loop means、dependence-aware coverage，也不替代 F 的同快照 `3×3` raw matrices、共同正谱、`q_U/u_U`、matched-`N_t=32` 与 force-level simultaneous receipts。文献 source bytes 未取得，当前生产分母仍为 `1/0/0/1`，不触发拟合或 score；`physical_score=null`、sealed inputs closed。本轮仅据论文表格做代数复算，未下载配置或测量数据。

### 2026-12-01 F-lane 三时刻正谱矩 force 交叉界（合成 CPU）

新增 [`f_lane_three_time_moment_force.py`](f_lane_three_time_moment_force.py) 作为现有非线性 joint-fit 的**独立、条件式 cross-check**，不替换 F 的 ground-state static-force estimand，也不影响 C 的 finite-T Creutz primary。假设同一 estimator 已得到正向且完成匹配有限 `N_t` 修正的 `C^f(T)`，并满足正谱表示 `C^f(T)=Σ_n A_n exp(−U_n T)`、`A_n>0,U_n≥0`。取 `T=5,6,7` 并按 `T=5` 权重定义 `x_n=exp(−U_n)`，则

```text
r = C6f/C5f = E_w[x]
v = C7f/C5f = E_w[x^2]
eta >= 1/(1+q_U),   q_U = excited/ground forward contribution at T=5
max(r, v/r) <= x0 <= r + sqrt((1-eta)/eta * (v-r^2))
U0 = -log(x0)
F0(Rmid=2.5) = U0(R=3)-U0(R=2)
```

`r<=x0` 来自 ground node 是最大 `x`；`v<=x0*r` 给出更强的下节点界 `x0>=v/r`。上界由正谱方差分解 `Var_w(x)>=w0/(1-w0)*(x0-r)^2` 及 `w0>=eta` 得出。代码逐半径传播输入 `r/v` 矩区间和 `q_U`，对不可能的 moment box 或不含正 ground node 的结果 fail-closed 为 `ABSTAIN`，然后用能量区间得到力区间。

[`f_lane_three_time_moment_force_20261201_v1/README.md`](f_lane_three_time_moment_force_20261201_v1/README.md) 和图展示一个显式 two-state 解析构造：`U0(R=2,3)=(0.35,0.46)`、`q_true(T=5)=0.05`，两种半径的 `r/v` 仅加减 `1e−7` 作为**确定性算术框**。将候选 `q_U=0.05,0.10,0.25,1,4,20` 扫描后，force interval 宽度依次为 `0.02445, 0.04513, 0.08555, 0.19154, 0.38801, 0.77874`；真值 `0.11` 落在所有合成区间内。松的 `q_U=20` 已给出约 `[-0.3066,0.4722]` 的无信息宽界，体现 overlap receipt 对功效的约束。两项负控为不一致的一、二阶矩以及错 radius stencil；合成场景 P/V/F/A=`8/6/0/2`。定向 `tests/test_wilson_f_lane_three_time_moment_force.py` 为 **7 passed**，`py_compile` 和 `git diff --check` 通过；诊断 source hashes **3/3**、artifact hashes **5/5** 匹配。图文明确标出它们不是统计 CI 或 coverage 校准。

![F-lane 三时刻矩给出的 conditional force interval](f_lane_three_time_moment_force_20261201_v1/force_interval_vs_q_upper.png)

数值实现以 binary64 `nextafter` 外扩，但 Python/libm 的 `log/sqrt` 不保证跨平台正确舍入，故本 helper 和图**不是**任意精度实数区间证明；输入端点也必须已分别包住真实比值。图上 toy 的 truth containment 仅验证这个 two-state 解析 fixture 和代码路径。物理生产分母仍 `1/0/0/1`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、Wilson C/F=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一步**：如有经授权且可校验的 source package，绑定每个 `R=2,3` 的正 forward `C5,C6,C7` 原始数组、配置/链 IDs 与 estimator；只按同 estimator 的 matched `N_t=16/32` receipt 修正后构造四个 ratio 的联合区间，并在既定 F-family alpha ledger 内同时认证 `r/v` 与 `q_U(T=5)`。随后并列报告本 cross-check 区间、primary nonlinear joint-fit 区间、precision/error-budget 剩余量和完整 P/V/F/A；独立 reviewer 核对同路径及正谱 premise。任一 source、coverage、Nt correction 或谱 premise 缺失即弃权，不以合成矩框或文献静态力替代。

### 2026-12-01 F-lane three-time moment force 的 `mpmath.iv` 算术交叉复核

新增独立 helper [`f_lane_three_time_moment_force_interval.py`](f_lane_three_time_moment_force_interval.py)、诊断 [`f_lane_three_time_moment_force_interval_diagnostic.py`](f_lane_three_time_moment_force_interval_diagnostic.py) 与[图文包](f_lane_three_time_moment_force_20261201_v2/README.md)。原 v1 保持不动；v2 对相同的 synthetic two-state `r/v` dyadic boxes 与 `q_U={.05,.1,.25,1,4,20}` 同时运行旧 binary64 `nextafter` helper 和新的 `mpmath.iv` 闭区间算术。新 helper 在 80 dps 对矩约束、`x0` node、`−log(x0)` 和 force 差逐级 outward enclosure，并将最后 binary64 端点再向外扩一 ulp；其输出在所有六个 `q_U` cell 都包含真实 `0.11`。force widths 与 v1 基本一致：`.0244473,.0451314,.0855476,.1915405,.3880072,.7787350`；逐端点差只有约 `1e−15` 至 `2e−15`，因此本轮收紧的是 elementary-function 的平台舍入边界，不是统计不确定度或区间功效。

![Wilson F moment force: binary64 与 interval 算术比较](f_lane_three_time_moment_force_20261201_v2/force_interval_binary64_vs_iv.png)

负控继续拒绝不一致一/二阶矩与错误半径 stencil；图以旧/新方法半透明区间重叠、truth 横线标示条件性 arithmetic cross-check。文本流：`stored r/v boxes + q_U -> interval positive-moment bounds -> interval x0 -> interval energies -> interval discrete force -> same synthetic truth contained -> physical source gate remains abstain`。代码把存储输入 endpoints 当作精确 binary64 dyadic 值；`mpmath.iv` 的实现语义仍依赖当前 pinned 软件版本，且本 helper 不校验输入 boxes 是否覆盖真实 ratio，更不证明正谱/非负能量、`q_U`、matched-`N_t` 修正或 joint coverage。

`tests/test_wilson_f_lane_three_time_moment_force_interval.py` **2 passed**；source hashes **5/5**、artifact hashes **5/5** 匹配，`py_compile` 与 `git diff --check` 通过。synthetic cells P/V/F/A=`6/6/0/0`，moment/stencil controls `2/0/0/2`；物理证据仍 `1/0/0/1`，C/F=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`、sealed inputs closed。下一步仍需取得同 estimator 的 matched `N_t=16/32` 原始 positive-forward traces、逐配置/链 IDs、共同正谱/污染及覆盖 receipts，再把四个 `r/v` 的 simultaneous intervals 接到此 arithmetic helper 和 primary nonlinear joint fit 交叉比较；没有这些来源时，不升级物理 gate。

### 2026-12-01 Gauge Connection 当前公开路径复核

重新按 `OSU-Q60a gauge configurations download/mirror` 与 `16^3×32 beta=6 quenched Wilson` 查询公开来源。可读的 [DESY Shared Lattices 页面](https://www.desy.de/user/projects/Lattice/SharedData.html) 明确自称是历史共享清单，并写明数据“might be available for use”；其 quenched 列表包含 Kogut 的 `16^3×32, β=6.0, 149 configurations`，但页面没有 raw URL、manifest、config IDs 或 checksums。[Chiu–Hsieh 原论文](https://arxiv.org/abs/hep-lat/0305016) 摘要和 §2 说明他们曾从 Gauge Connection 取回 `16^3×32, β=6.0` Wilson-gauge 的 100 个配置；当前论文页面只记录历史获取方式，不提供可核验下载清单。本轮对 `http://qcd.nersc.gov/` 与 HTTPS 入口的浏览器读取均返回 `not accessible via this tool`；这只表示当前检索通道无法读取，不足以证明其他授权渠道或镜像不存在。

工作树文件名盘点中出现的 `raw_matrices.npz` / `raw.npz` 都在既有 synthetic panel 或 `source_fixture` 诊断目录；它们不能作为物理 Wilson loops。新一轮搜索没有增加 verified raw package、manifest、per-config IDs、周期边界或 matched `N_t=16/32` identity。source catalog gate 仍 P/V/F/A=`1/0/0/1`；C 的 finite-`T` Creutz 与 F 的 ground-state force 不启动 fit，也不改变 estimand。

文字流：`DESY 历史共享清单 + 论文的 Gauge Connection 取回叙述 -> 只有 metadata / 历史访问证据 -> 现有公开入口无法在本检索通道读取且未找到 raw manifest -> 不把论文引用或 synthetic NPZ 当 bytes -> raw-source receipt 缺失 -> C/F abstain`。后续只查可公开验证、带 checksum/ID 清单的镜像；若没有这类 artifact，则停止重复同一公开检索，不把 `149/100` 论文数相加为配置数，也不据此假定独立或配对。Wilson 两 lane 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 NERSC 当前 HPSS 与旧 Gauge Connection 的接续边界

补查 NERSC 当前一手文档后，source 路径从“旧站无法直接浏览”细化为**可验证的授权路径候选**：[当前 HPSS 文档](https://docs.nersc.gov/filesystems/archive/)说明 HPSS 仍提供长期归档，`hsi`/`htar` 需 NERSC 用户 token，站外可走 Globus；[Science Gateway 文档](https://docs.nersc.gov/services/science-gateways/)说明只有数据所有者把 HPSS home/project 下的 `www` 目录设为 world-readable，才能通过 `portal.nersc.gov/archive/...` 无认证公开读取。该机制使“旧数据一定已消失”不成立，但**没有证明** `qcd.nersc.gov` 的历史 Gauge Connection catalog 已迁移到 HPSS，也没有给出 OSU-Q60a 的 HPSS path、项目所有者、manifest 或 raw file URL。针对 `site:portal.nersc.gov/archive OSU-Q60a` 等查询没有发现索引结果；搜索引擎无结果不是全站目录不存在的证明。

文字流程：`旧论文 archive label -> NERSC 当前 HPSS / Globus / owner-published portal 是三条可能接续方式 -> 当前公开检索未找到 exact path/manifest -> 不假设历史 catalog 映射，不抓取凭据或联系他人 -> source gate 仍 P/V/F/A=1/0/0/1`。后续只在获准 NERSC 身份或可审的公开 project URL 已存在时，按 `OSU-Q60a`/Kilcup producer 线索查 catalog；先导出 ensemble metadata、ordered config IDs、文件 checksum、header geometry/BC/action 与授权范围，再决定是否下载。若只有论文计数或无身份的 `www` 目录，仍不能当作数据 receipt。C 的 finite-`T` Creutz 和 F 的 ground-state force 均不拟合；两 lane 继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 JLDG 当前公开目录的 exact-geometry 交叉核查

再次核对 [JLDG ensembles/configurations 官方目录](https://www.jldg.org/ildg-data/index.html)（页面标注 2026-09-14 更新）：目录说明 ILDG/JLDG VO 成员可访问配置，并可通过 faceted catalog 导出 QCDml XML 与 configuration LFN；页面列出的七组数据均为 dynamical-flavor ensembles，其中最接近的 `16^3×32` 两味 JLQCD 数据使用 overlap fermion 与 RG-improved gauge action。该页面没有列出目标需要的 quenched Wilson-gauge `β=6.0, 16^3×16` 或 `16^3×32` ensemble，也没有 C lane 所需的正向 `3×3 C_ij(R,T)` traces、stout/kernel 定义和 per-configuration checksums。

证据范围只到这个 JLDG landing page 的七项公开清单：它不是 ILDG 全局 catalog 的完整性证明，不能推出别处不存在匹配数据；页面提及的 VO 访问也不是本次获得了授权或 raw bytes。历史 DESY 清单中 Kogut 的 `16^3×32, β=6.0` 记录仍只是 metadata lead，尚无可绑定的现代 QCDml/LFN、ordered config IDs 或校验和。

文字流：`JLDG 七项目录 + QCDml/LFN 机制 -> 最近几何候选仍是两味、非 Wilson gauge action -> 无目标 quenched-Wilson exact match / raw loop package -> 不以 action 或几何近似替代身份 -> source receipt 不增加，P/V/F/A 保持 1/0/0/1`。若执行者已有获准的 ILDG/JLDG VO 身份，下一步只在 faceted catalog 按 `N_f=0, β=6.0, Wilson gauge, N_s=16, N_t=16/32` 查询并保存返回 XML/LFN、每个配置 checksum、header geometry/BC/action 与授权范围；没有访问身份时停止重复公开搜索，也不尝试绕过门控。即使找到 gauge bytes，仍需另行证明目标配置身份/配对关系并取得 estimator-matched loop matrices、共同正谱、热污染界和 coverage receipts。Wilson C finite-`T` Creutz 与 F ground-state force 继续分轨、`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 C-lane Taylor helper 的数值输入拒绝边界

独立复核 `c_lane_projection_taylor.py` 时发现 `_finite_array` 先检查 `np.isrealobj`、再强制 `dtype=float`，因此形如 `"0.8"` 的文本会被静默当作测量值；大于 `2^53` 的整数也可能在转成 binary64 时丢失低位。现改用共享 `core.numerics.as_real_float_array`，再分别检查 shape 与 finite。现在 bool、complex、object/string dtype、float64 不可精确表示的整数和非有限值均走拒绝路径；数值单位、支持域和 Creutz 公式不变。

新增参数化负控覆盖文本 pilot、`2^53+1` pilot 与文本 `projected_second_moment_upper`。Wilson 所选 C/F lane 聚焦回归 `tests/test_wilson_c_lane_projection_taylor.py tests/test_wilson_lane_contract.py tests/test_wilson_f_lane_three_time_moment_force.py tests/test_wilson_f_lane_three_time_moment_force_interval.py tests/test_wilson_source_snapshot_reader.py` **43 passed**；随后 PR #6 全仓 `tests` **767 passed in 135.11 s**，本 helper `py_compile` 和 `git diff --check` 通过。该测试证明软件与输入转换拒绝行为，不证明 C/F 物理数据的来源、覆盖、谱条件或污染界。C 公式约定另由代码复核：`(W25,W26,W35,W36)` 权重 `(-,+,+,-)`；对 `W(R,T)=exp[-σRT−μ(R+T)]` 精确代入得 `χ(2,5)=σ>0`，常数边界项抵消。用现有 `creutz()` 对 `σ=.4, μ=.2` 的合成面积律数值计算返回 `.40000000000000036`，与预期差 `3.33e−16`；因此 C 继续是绝对有限-T `χ(2,5)`，不改成 F 的基态力。

文字数据流：`raw pilot / four mean boxes -> shared strict numeric conversion -> exact shape + finite check -> SU(3) support/positivity -> projection/log-box intersection -> valid conditional interval; malformed or lossy input -> reject`。接下来只需将此修正纳入 PR #6 并做全仓 CPU 回归；production C 仍需获准 calibration transaction、独立 dependence/coverage/review，F 仍需 matched-`N_t=32` 的 GEVP/thermal/mixed 与正 reference-force / error-budget receipts。两 lane 保持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 F-lane 四时刻 Hausdorff pencil 力界（合成 CPU）

为了检验现有 `T=5,6,7` 正谱矩界是否还能在同一统计量内收紧，新增 [`f_lane_four_time_moment_force.py`](f_lane_four_time_moment_force.py) 与[图文报告](f_lane_four_time_moment_force_20261201_v1/README.md)。令同一正向谱 `C^f(T)=Σ A_n exp(−U_n T)`、`X=exp(−U_n)`，以 `T=4` 权重定义 `m_j=C(4+j)/C(4)=E[X^j]`。对任意固定 `z=(a,b)`，有

```text
0 <= E[(x0-X)(a+bX)^2] = zᵀ(x0 M0-M1)z
M0=[[1,m1],[m1,m2]], M1=[[m1,m2],[m2,m3]], x0=exp(-U0)
therefore x0 >= zᵀM1z/(zᵀM0z).
```

实现用 moment-box 中心只挑一个 Rayleigh 向量；**是否改进下界**由 `mpmath.iv` 在整个存储 binary64 dyadic 区间上包住分子与分母决定。分母区间不严格为正、向量不稳定或结果不比旧 `max(r,v/r)` 下界强时，保留旧三时刻界或 fail-closed；现有 `q_U(T=5)` 仍独立给出 `x0` 上界。随后逐半径传播 `−log(x0)` 并形成 `U0(R=3)-U0(R=2)` 区间，没有改动 primary joint fit 或 F estimand。

![F-lane 三时刻与四时刻力界对比](f_lane_four_time_moment_force_20261201_v1/three_vs_four_time_force_bounds.png)

在已存两态 toy 的 `q_U={.05,.1,.25,1,4,20}` 扫描里，新的区间宽度依次为 `1.09e−5, .02070, .06111, .16711, .36358, .75431`；旧三时刻宽度为 `.02445, .04514, .08555, .19155, .38802, .77875`。六档均覆盖输入的 `0.11` toy force；`q_U=.05` 下最明显的收紧来自两态有限矩数据使 Rayleigh quotient 接近最大节点。另一个总 `q_U=4` 的三态弱 overlap toy 也覆盖真值；精确单节点/秩一控制确认中心矩阵近秩亏时退回旧界；错时间 stencil 与无序矩控制均拒绝。合成分母=`10/8/0/2`，生产物理分母仍=`1/0/0/1`。

定向 `tests/test_wilson_f_lane_four_time_moment_force.py` **5 passed**；报告保存了公式、完整 toy source/config、P/V/F/A、逐 `q_U` 区间、图和 SHA-256。文字流程：`同 estimator 的正向 C4…C7 -> 联合矩区间 -> 中心仅挑固定 z -> 全区间 Rayleigh 算术 -> max(旧下界,新下界) + q_U 上界 -> 两个 ground energies -> 绝对离散静态力 -> 与 primary fit 作描述性交叉检查`。

这是理论约束的合成传播屏，不是统计 CI 或 coverage 证据；它假设四个时刻来自同一 estimator、同一正谱与 matched `N_t` 修正，并要求两半径 moments 和 `q_U` 在 F 的 frozen family alpha ledger 下共同覆盖。尚需真实 `N_t=16/32` 正向 raw matrices/IDs、热与 mixed 校正、独立谱/overlap receipt、正 reference-force 下界、精度预算和独立审阅。当前不能用此 toy 关闭 F gate：F=`GROUND_STATE_FORCE_UNCERTIFIED`，C/F=`NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。生产输入到位后，可将该界作为 primary nonlinear joint-fit 的独立描述性 cross-check；若矩阵近奇异或共同 coverage 不成立，则保留 abstain，不再扩相同 synthetic 网格。

### 2026-12-01 C/F 理论约束 follow-up：数值包络与 moment 可行性

**C：** 复核发现只在求和值后做一次 `nextafter` 不足以包住前面各次 `log` 舍入。输入 `p=mu=[0.8,nextafter(0.8,+∞),0.8,0.8]`、投影区间 `[-1,1]` 时，高精度 stored-value 真值为 `χ=1.387778780781445502…×10⁻¹⁶`。旧实现给出约 `1.1102230246251566×10⁻¹⁶` 的窄交集并漏真值。现用 `mpmath.iv` 对各角的 log 和、中心、投影系数 `g_i=s_i/p_i`、`g·p` 及线性化校正同时向外包络；因此也纳入 binary64 reciprocal 系数的舍入差。修复后 log-box/交集为 `[1.3877787807814452e−16,1.3877787807814457e−16]`，包含 100 位 Decimal 对照值。第二个负控 `p_i=.5, μ_i=10⁻¹⁰⁰` 不再因 `(μ−p)/p` 舍入成 `−1` 报错，返回包含零的条件区间 `[-3.66e−99,3.66e−99]`。这仅验证 stored binary64 输入的算术传播；六事件同路径、正均值箱覆盖、依赖/gap/TV 与 finite-T 主测量仍须真实来源证明。

**F：** 边缘约束 `0≤m3≤m2≤m1≤1` 不足以确保 `(m1,m2,m3)` 来自 `[0,1]` 上的正谱测度。三阶 Hausdorff 必要 PSD 条件为 `M1=[[m1,m2],[m2,m3]]⪰0` 与 `M0−M1=[[1−m1,m1−m2],[m1−m2,m2−m3]]⪰0`。当两半径都取 degenerate box `(0.8,0.6,0.5)`、`q_U=4` 时，旧三时刻 fallback 会返回 force interval，但 `det(M0−M1)=−0.02` 已证明 moment set 为空。现以 `mpmath.iv` 对整输入 box 检验两矩阵对角元与行列式；仅当必要主子式被证明为负时返回 `ABSTAIN_HAUSDORFF_INFEASIBLE_MOMENT_BOX`，不让不可行输入经 rank fallback 生成区间。该负控输出 determinant 上界 `−0.02000000000000003`，没有 force interval；合法箱若包络太宽仍只标记 not-disproved，不声称证明其可行。

复现与回归：`tests/test_optimize_chebyshev_baseline.py tests/test_optimize_d11_spectral_fraction_certificate.py tests/test_wilson_c_lane_projection_taylor.py tests/test_wilson_f_lane_four_time_moment_force.py` **76 passed**。本段文字和上述报告图共同构成诊断记录。C/F 生产证据仍 `1/0/0/1`：C 的 finite-T `χ(2,5)` 与 F 的绝对基态离散静态力各保持原 estimand；两者 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。四时刻矩 bridge 还需为 `T=4,7` 新增同 estimator 热污染界，且 `q_U(T=5)` 必须覆盖全部遗漏激发态；当前冻结的 q/h/x force corners 只覆盖 `T=5,6`，不能外推替代。

### 2026-12-01 C-lane 向外比值与 Taylor 余项极值

在 `1f00131` 的区间算术修复上，改为先向外包住 `W26 W35/(W25 W36)` 再取 log。余项用 `z=μ/p`、`κ=|g|p` 的凹函数 `log(z)−κ(z−1)`，在两个端点和可能的内部极值 `z=1/κ` 取向外包络，再按符号累加。这样保留 actual stored `g` 与 `g·p` 修正，同时消除同一 `μ` 在两个区间项中被当作独立变量而引入的一阶区间宽度。在 `p=.5`、四角对称 half-width `.004/.002` 且投影固定为零的构造格中，Taylor 宽度分别为 `1.2868679e−4`、`3.2085590e−5`。点盒相消的 Decimal 对照仍被包含，正下界 `1e−100` 的宽盒返回有限区间，非正下界弃权，非法投影端点拒绝。见[六情景文本诊断](c_lane_ratio_enclosure_20261201_v1/README.md)。

C-focused、lane contract、snapshot reader 和 evidence adapter 合计 **101 passed**。这是给定 binary64 输入的条件算术结果。生产仍需获准的同路径 loops、独立 pilot、四均值盒同时覆盖、用报告中的实际系数构造的 projection/second-moment receipt、gap/TV 与 MBB coverage。物理证据 P/V/F/A=`1/0/0/1`，C=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

本轮 PR #6 整仓 CPU 回归在上述 C 改动后 **810 passed in 169.66 s**；这一结果只说明仓库 CPU 合同/诊断回归通过，不补齐同路径生产 loops 或其统计覆盖收据。

### 2026-12-01 TIFR/ILGTI 可见 gauge-config 列表核查

新增检查 [TIFR/ILGTI 的 quenched-QCD 页面](https://theory.tifr.res.in/~sgupta/ilgti/physics/0flav.php)及其链接的[可用配置列表](https://theory.tifr.res.in/~sgupta/ilgti/physics/configs.php)。入口页说明“部分 gauge configurations 可按请求获取”；当前可见列表只列 `N_f=2, N_t=4` 的 staggered configurations，并未列出本任务所需的 quenched Wilson `N_s=16, N_t=16/32` ensemble。该页面没有目标 ensemble 的 raw-byte URL、manifest、configuration IDs 或 checksums，因此它是一个**申请制数据线索**，不是可直接消费的 source package。

文字诊断：`TIFR 当前公开列表 -> 只显示 N_f=2, N_t=4 staggered -> 与 quenched Wilson 16^3×16/32 不匹配 -> 没有 raw bytes/manifest/IDs/checksums -> 不进入 C/F measurement -> source gate 仍 P/V/F/A=1/0/0/1`。这只描述该页面所列出的配置；不证明该组没有未列出的其他数据。本次没有下载数据或发起外部联系，故没有产生 source receipt。

此检查排除的是“把该公开列表直接当作目标输入”这一执行路径；它没有解决数据获取。若后续存在获准的申请回复或其他 exact-match package，先记录 owner/source、action/β、`N_s×N_t`、BC、ordered configuration IDs、raw-byte checksums 和数据授权，再核验 reader 与 estimator。任何字段不符或文件仍不可得时，保留 C finite-`T` Creutz 与 F ground-state static force 两条 lane 的 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed；不以 `N_f=2,N_t=4` 数据或论文均值替代目标 ensemble。

### 2026-12-01 JLDG/ILDG live facet 查询：公开目录无目标 quenched ensemble

从官方 [JLDG catalog 页面](https://www.jldg.org/ildg-data/index.html)进入其 [QCDml Faceted Navigation](https://www.jldg.org/facetnavi/)，按该页面脚本调用的 live `getfacet.php` / `getensemble.php` 做只读查询。完整 POST filters 和原始 JSON responses 保存在[审计报告](jldg_quenched_catalog_audit_20261201_v1/README.md)及 [`responses.json`](jldg_quenched_catalog_audit_20261201_v1/responses.json)，每项产物另有 SHA-256 清单。

`rgrid=ldg` 返回 247 个 ensemble；`numberOfFlavours` 只有 `2:85, 2+1:104, 2+2:58`，没有 `0`，exact `numberOfFlavours=0` 查询返回 0 个 ensemble。`size` facet 有 `16/16/16/32` 的 41 项，没有 `16/16/16/16`。再限制到 `size=16/16/16/32` 与 `gluon=plaquetteGluonAction`，beta facets 只有 `2.1, 2.10, 5.2, 5.25, 5.29, 7.2`；追加精确 `beta=6.0` 或 `6.00` 均返回 0。图文数据流为：`ILDG catalog -> flavor facets have no Nf=0 -> target 16^3×16 absent -> 16^3×32 + plaquette has no beta=6.0 -> no matching public metadata -> C/F source gate abstains`。

因此当前 **公开 ILDG facet catalog** 不是目标 quenched Wilson source；这不排除 catalog 之外未公开、申请制或私有数据。本轮仅查 ensemble metadata，没有下载 gauge bytes 或 measurements，也未改变 C/F 生产分母 `1/0/0/1`。后续若 exact-match package 出现，仍需独立验证 owner/source、action/β、geometry/BC、ordered configuration IDs、byte checksums、reader hash、授权，以及 lane-specific estimator、覆盖与 contamination receipts；否则维持 C finite-`T` Creutz、F ground-state static force 分轨并保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-01 Zenodo exact-geometry Nt=32 partial-source lead

发现公开数据记录 [Zenodo 17494830](https://zenodo.org/records/17494830)，QCDML path 为 `mc://ldg/rqcd/qcdML/ens_004_selected`。记录直接声明这是**为机器学习用途选出的 quenched configurations**，metadata 为 `16^3×32`、Wilson plaquette gauge action `beta=6.0`、HMC/OMF4、20 steps、`tau=2.0`；许可标为 CC BY 4.0。单一 tar 文件为 755,005,440 bytes，记录 MD5 为 `dd7812a832c7b1101195a8210ad2fc9e`。页面没有展示 selected config 数量/trajectory IDs、BC、循环测量或 Nt=16 配对关系；本轮只核对公开 metadata，没有得到完整 archive 或 raw measurement receipt。

该记录是目前找到的 Nt=32 exact-geometry/action 候选，可能在将来做格式/parser 与单 Nt=32 development pilot；它不是 matched `Nt=16/32` 数据，也没有证明 selected subset 可代表原 Markov chain 或能提供本任务的 stout/kernel 及 per-configuration Wilson-loop estimator。由于完整文件约 755 MB，当前来源通道测得吞吐约 0.1 MB/s，且单 Nt=32 子集不能关闭 F lane 的 matched-pair gate，本轮没有保留 partial download，也不启动该长时下载。

文字流程：`Zenodo exact Nt=32 metadata -> selected-for-ML subset / IDs 与 BC 未展示 -> 不是 Nt=16/32 matched chain -> 不代替 C 的同路径 loop measurement 或 F 的正谱/热污染 bridge -> source receipt 仍缺 -> C/F abstain`。若后续把它用于 development，先下载完整 tar、逐字节核 MD5，再审 tar 内 config IDs、header geometry/BC、Markov selection 与 license scope；在此之前不将公开描述当成 source bytes。
**既有 lane-contract 数值交叉核对：**C 继续用同配置四角均值的有限-T `chi(2,5)`，`alpha_C=.025`，主 MBB lengths `2/5/10`、10,000 draws、invalid fraction `<=1%` 与 hull half-width `<=.02`；条件 support route 用正确的 `ReTr/3∈[-1/2,1]`。F 继续评估绝对 ground-state `U0(3)-U0(2)=a_s a_t F(2.5)`，不以 C 的有限-T 量替代；positive-force 下界、matched-`Nt=16/32` 污染 receipts 与既有 `1.5/1.5/1%` q/h/x、`5%` systematic、`5%` statistical、`10%` total 预算仍是分开的必需门。以上是合同阈值复核，不是实际 alpha spending、污染界或力测量。

Wilson C 仍是 finite-T Creutz，F 仍是 ground-state static force；两 lane `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-01 LATTICE2025 公开 Nt=32 配置的字节级开发诊断

上一节的“仅核对 Zenodo metadata、没有 raw bytes”只描述 Zenodo tar 下载状态；本轮另从作者公开仓库的 pinned convenience files 取到了三份配置，不是完整 Zenodo archive。上游 README 给出 16³×32 quenched Wilson plaquette β=6.0 的四个拓扑分层配置：282/Q=0、472/Q=2、329/Q=4、591/Q=8；**不能把这四个为机器学习演示而挑选的配置当成有序、代表性的 Markov chain。**本轮实际 hash/bytes 审计 Q0/282、Q2/472、Q8/591；Q4/329 bytes 未纳入本轮。

新增 [`public_selected_config_audit.py`](public_selected_config_audit.py) 和[字节/链接图文报告](public_selected_config_audit_20261201_v1/README.md)。该文件固定到上游 LATTICE2025 commit `032520642d25c3570300168ee6312823b8934550`；本地 75,498,627-byte Q0 convenience tensor 的 Git blob SHA-1=`dc5778fa09672311ec52d11af0b6e66b3b36c29f`，SHA-256=`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`。ZIP 成员与 CRC、payload 长度均通过；脚本只用 `pickletools` 检查固定 opcode/global 白名单，没有执行 pickle。tensor 是 little-endian complex128，形状 `(4,16,16,16,32,3,3)`，共 524,288 条 link。pinned `spectrum.py` 的 `U.shape[1:5]` 与 `qcd_ml` 的 `U[mu]`/periodic roll 源码共同支持方向首轴约定 `U[mu,x,y,z,t,color,color]`。

全量 binary64 开发诊断：`||U†U-I||F` 中位数 `2.5886e-12`、p99 `2.5224e-11`、最大 `3.1134e-8`；`|det(U)-1|` 中位数 `2.2419e-12`、p99 `1.81198e-11`、最大 `1.56291e-8`。按上游周期 shift 条件计算的六个 plane mean `ReTr(P)/3` 范围为 `0.592711…0.594303`，总体六面平均 `0.593359`。这些量没有独立误差 enclosure，也不是链统计。图文流：`pinned Q0 bytes -> allow-listed tensor/axis checks -> 524288-link residual distribution + six plane means -> selected single config only -> C/F estimator/source gates remain open`。

本轮也用 Q0 真实公开 tensor 做了[Optimize D11 CPU link/slice smoke](../optimize_gaussian/d11_public_config_smoke_20261201_v1/README.md)，并对 Q0/Q2/Q8 做了 identity-kernel 的有限-T Creutz 几何 code smoke（见下文），但未运行主选 stout kernel。**与 Wilson estimand 的边界：**C 仍需同一可审 exporter/kernel 下的空间 stout `Wbar(2,5), Wbar(2,6), Wbar(3,5), Wbar(3,6)` 配对 ensemble means、独立 pilot 与 MBB/coverage；F 仍需匹配 Nt=16/32 的 `C_ij(R,t)`、共同谱/热与 mixed 污染界、正 reference-force 下界及冻结误差预算。这三份 topology-selected Nt=32 配置不能补其中任何一项。记录 17494830 的 755 MB Zenodo tar 本轮仍未下载；这不影响已经核验的 GitHub convenience files，也不等于完整 archive receipt。

**下一位执行者：**当前 Q0/Q2/Q8 三份文件只支持 parser 和 identity-loop 几何开发；Q4 文件仍缺，不需为凑齐“四点”而把拓扑标签样本升格成 ensemble。如果接入 loop producer，必须固定每个 config 的 source/trajectory ID、方向/边界/归一化、stout kernel 实际更新顺序及 raw-byte hash，先报告每个配置的四个 C loop means 与 planned/valid/failed/abstained 分母；不能从 identity-loop 或 plaquette 均值推断 stout 结果。C 推断仍需可审的 kernel 与代表性有序链。F 只有拿到匹配空间体积和源身份的 Nt=16/32 matrices 后，才继续 q/h/x contamination 与 ground-state force 校准。当前 C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**C 几何计算的额外开发证据：**在 Q0/Q2/Q8 三份配置上，按方向 3 为时间、三个空间方向和所有 periodic translations 得到 identity/no-smearing loop means。三个单配置 `chi(2,5)` 依次为 `0.2270187892`、`0.3082482600`、`0.0484815901`；每份的 3 个方向×4 个 `(R,T)`×3 个起点显式路径都 **36/36** 与向量化路径一致，最大归一化复 trace 差分别 `2.97e-16`、`2.80e-16`、`2.65e-16`。图中并列了三份配置的 loop means 与 Creutz 组合；这些 topology-selected 单配置值的跨度说明它们不是可直接重采样的等价 Markov blocks。[第二张图](public_selected_config_audit_20261201_v1/identity_creutz_smoke.png)展示 loop 输入与代数合成。该量是未 smearing、拓扑荷分层单配置的 code smoke；它不是主选 spatial-stout `rho=0.10,n=5` 的 ensemble estimator，不能套用 `0.02` 精度门、block bootstrap 或作物理结论。

**三配置跨 Q reader 扩展：**同一脚本通过三个不同 public file 的 pinned SHA-256/Git-blob SHA-1、ZIP CRC、严格 pickle opcode allow-list、共同 shape/stride 与非有限值检查。三个配置合计 1,572,864 条 link；Q0/Q2/Q8 的 unitary Frobenius p99 分别为 `2.5224e-11`、`2.4326e-11`、`2.3820e-11`，最大分别为 `3.1134e-8`、`3.1133e-8`、`3.1133e-8`；determinant 最大误差分别 `1.5629e-8`、`1.5628e-8`、`1.5627e-8`。三个文件的最大 Gram/determinant 尾值均落在 `(mu,x,y,z,t)=(1,3,14,12,10)`。该跨文件一致性支持 parser/轴映射的开发判断，但重复的最大位置和相近尾值仍是应单独审查的数据特征；不得把数值接近解释为独立性。图文报告的文件/格式分母为 `3/3/0/0`，不代表物理覆盖或 Markov 样本数。

### 2026-12-01 spatial stout CPU candidate 与有限-T Creutz 几何交叉核对（v1 已作废）

**重要更正：**本节后续的 v1 stout 数值已失效，见下方 2026-12-01 v2。独立 nested-coordinate staple reference 揭示 `spatial_stout_cpu.py` 先取 `current[mu]` 移除了 direction 轴，却仍以 `axis=1+mu/1+nu` 做 periodic roll，导致空间轴错一位；旧 gauge-covariance 自检也用了相同错位，因此不能发现错误。v1 报告目录保留为审计轨迹，并已在 README/summary 标记 `INVALIDATED`；不得引用其 stout `chi` 数值或 smearing 变化。

新增 [`spatial_stout_cpu.py`](spatial_stout_cpu.py) 和 [`spatial_stout_public_selected_diagnostic.py`](spatial_stout_public_selected_diagnostic.py)，并生成[图文报告](spatial_stout_public_diagnostic_20261201_v1/README.md)。CPU candidate 按 Morningstar–Peardon analytic stout 约定，对三个空间方向同时更新，`rho=.10`、5 个全场步骤，时间方向权重为零且 temporal links 原样保留；输入轴 `(mu,x,y,z,t,color,color)`，周期边界，矩阵指数经 Hermitian eigendecomposition。几何 observable 仍选定有限-T Creutz `chi(2,5)=-log W36-log W25+log W35+log W26`，四个 loop 使用 smoothed spatial legs 与未 smoothed temporal legs，对三空间取向和全 translations 平均。该 stout 约定参照 [Morningstar–Peardon](https://arxiv.org/abs/hep-lat/0311018)，但本地 candidate 尚未与独立 production kernel 做逐位/容差等价认证。

在 topology-selected Q0/282、Q2/472、Q8/591 三份公开 `16^3×32` gauge-only 文件上，每份 4 个 loop shape × 3 个取向 × 131,072 个起点都有效，矩形总数 `4,718,592/4,718,592`；36 条显式路径/配置与向量化 contour 对照合计 `108/108`，最大 `|ΔTr/3|` 为 `2.86e-16`。小格点 identity-field 固定点、temporal link 精确保留和随机 SU(3) gauge covariance 检查通过，最后一项 residual `1.82e-15`。单配置结果为：Q0 `chi_id=0.227018789`、`chi_stout=0.474579923`；Q2 `0.308248260`、`0.689361731`；Q8 `0.048481590`、`0.253829057`。图左按配置展示 identity/stout 的四个 loop means，右图并列有限-T chi。数值变化是同一公开单配置上 kernel/observable 的开发结果，不是统计显著性或物理 smearing 效应；无 ensemble error bar。

manifest source/artifact hashes **8/8** 匹配，脚本 `py_compile` 通过。该工作关闭了主选空间 stout 和有限-T Creutz 路径在公开 link bytes 上的一个 CPU geometry development gap；未证明生产 kernel 一致性、目标 `Nt=16` 有序 ensemble、MBB coverage、`0.02` precision gate，也未做 F lane 的 matched-`Nt=16/32` loop matrix、q/h/x 污染界、positive-force lower bound 或误差预算。报告使用的配置按拓扑标签挑选，不能用于链推断。C 仍是 finite-T Creutz；F 仍是 ground-state static force；两 lane 保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

诊断流：`pinned public gauge bytes -> CPU spatial stout rho=.10 x 5 -> W(2,5),W(2,6),W(3,5),W(3,6) -> finite-T chi(2,5) -> explicit contour checks -> stop before MBB/physics inference`。下一步先对 kernel 做独立实现交叉核对并把 target `Nt=16` raw config/trajectory IDs、ordered chain 和同配置四角 loop means 绑定到 source receipt，再跑冻结的 MBB/coverage/precision procedure。F lane 继续单独从 matched-geometry correlation matrices 建立正谱与 thermal/mixed contamination upper bounds；不得用这次 Nt=32 C-geometry smoke 替代 F 的 ground-state force evidence。

### 2026-12-01 spatial stout axis 修正后的独立路径参考与有限-T Creutz 重算

修正 `spatial_stout_cpu.py`：每个 `u_mu=current[mu]` 已移除方向轴，因此链接数组的 `x/y/z` 轴是 `0/1/2`，staple shifts 现用 `mu/nu`；gauge transformation 自检也对去方向轴的 `gauge` field 使用正确空间轴。新增独立 nested-coordinate reference，显式构造两种 staples：`U_nu(x) U_mu(x+nu) U_nu†(x+mu)` 和 `U_nu†(x−nu) U_mu(x−nu) U_nu(x−nu+mu)`，不调用 `np.roll`。在 deterministic `2×3×2×2` random SU(3) patch 上，roll candidate 与 direct-coordinate reference 的最大 link 差为 **0**；identity fixed-point 改变 `0`、temporal links 精确不变、正确 gauge transformation covariance residual `1.8611e-15`，四项自检 P/V/F/A=`4/4/0/0`，阈值 `2e-12`。

随后在相同 Q0/282、Q2/472、Q8/591 topology-selected public `16^3×32` gauge bytes 上重跑 `rho=.10,n=5`、四种 loop shapes、三个空间取向及所有 translations：矩形 **4,718,592/4,718,592** 有效，显式 contour crosscheck **108/108** 有效、最大单配置 `|ΔTr/3|` 为 `2.831e-16 / 3.377e-16 / 3.686e-16`。正确实现的有限-T 单配置结果：Q0 `chi_id=0.227018789`, `chi_stout=0.137302528`; Q2 `0.308248260`, `0.145545008`; Q8 `0.048481590`, `0.056817105`。修正前的 stout 值 `0.474580 / 0.689362 / 0.253829` 由错轴实现产生，现已作废；新旧差值不得当作物理 smearing 结论。图左对照所有四个 loop means，右图并列各配置有限-T `chi(2,5)`；仍没有统计误差。

有效的[图文报告 v2](spatial_stout_public_diagnostic_20261201_v2/README.md) 保存 corrected source snapshots、summary、protocol 与 SHA-256 manifest，artifact hashes **8/8**。报告明确将该 kernel 限定为 CPU development candidate；仍未与独立 production kernel 逐位/容差认证，也没有目标 `Nt=16` ordered chain、MBB coverage、`0.02` precision gate，或 F lane matched `Nt=16/32` matrices、正力界和污染预算。C 仍是 finite-T Creutz，F 仍是 ground-state static force；两 lane 维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

修正后的诊断流：`pinned public gauge bytes -> correct (mu,nu) spatial axes -> independent explicit-coordinate staple reference -> Q0/Q2/Q8 stout loops + contour crosschecks -> finite-T chi(2,5) -> stop before chain inference`。下一步应将正确轴/方向合同与另一套独立生产实现对照，然后绑定 target `Nt=16` raw IDs 与 ordered chain，执行冻结 MBB/coverage/precision 程序；不得回用 v1 数值。

### 2026-12-01 空间 stout 的独立坐标与 SciPy `expm` 五步复核

为把前一节“仅独立重算 staple 路径”的交叉核对扩至完整非线性更新，新增 [`spatial_stout_expm_reference_diagnostic.py`](spatial_stout_expm_reference_diagnostic.py) 和[五步图文报告](spatial_stout_expm_reference_20261201_v1/README.md)。诊断按 Morningstar–Peardon 原始 stout 定义逐坐标构造 forward/backward staples，并通过 `scipy.linalg.expm(iQ)` 求矩阵指数；现有候选则使用 `np.roll` 和 Hermitian `eigh`。原始论文 Eqs. (1)–(3) 明确给出两个 staple 项、`Q` 的 traceless anti-Hermitian 投影及 `U'=exp(iQ)U` 更新：[Morningstar & Peardon, arXiv:hep-lat/0311018](https://arxiv.org/abs/hep-lat/0311018)。

固定输入为 seed `20261201` 的 periodic random SU(3) 场、shape `2×3×2×2`、`rho=0.10`、空间三个方向同时更新、时间 link 原样保留、5 次完整迭代。每步 72 条 spatial link 全部逐项比较；最大 candidate/reference link Frobenius 差随步次由 `1.591e-15` 增至 `3.481e-15`，最大矩阵元差为 `2.364e-15`。explicit/`expm` 路径的最坏 Gram residual 为 `1.515e-15`，`|det(U)-1|` 最坏为 `1.346e-15`，两实现 temporal link 变化均精确为 0。图左给出五步累计实现差并与 `5e-12` 接受阈值比较；图右给出参考输出的逐步 SU(3) 残差。step 分母 planned/valid/failed/abstained=`5/5/0/0`，artifact manifest `8/8`，源码快照与 live source 匹配；脚本 `py_compile` 和 `git diff --check` 通过。

**依赖版本说明：**本机运行时 SciPy 为 `1.18.0`，仓库 `requirements.txt` pin 为 `1.18.1`；诊断协议和快照记录了这一差异。因此本次数值是当前环境内的实现 cross-check；在 pin 版本上复跑可进一步确认版本稳定性。该 CPU fixture 关闭了“独立 matrix exponential + 多步累计”这一局部实现交叉核对，但没有比较生产 kernel/exporter，也没有任务 source bytes。C 仍缺 target `Nt=16` 同配置四角 loops、ordered chain、MBB coverage 和 `0.02` precision receipt；F 仍缺 matched `Nt=16/32` matrices、独立 q/h/x 污染界、正力下界和误差预算。两个 estimand 继续分轨，`NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一位执行者：**获取获准的 production stout implementation/source snapshot 后，绑定输入 link byte hash、direction/coordinate order、BC、rho、迭代顺序和时间向 link policy；在同一小片 source 上与 nested-coordinate/`expm` reference 比较逐链接输出和每步 SU(3) residual。只有 exporter/kernel 等价经独立审阅后，再给真实 target `Nt=16` ordered source 生成四角 loop means 和 block IDs，运行冻结的 C-lane MBB/coverage/precision 规则。SciPy 可先在仓库 pin `1.18.1` 下重跑；不要用这个 synthetic fixture 推断生产 smeared loop 或 C/F 物理结果。

### 2026-12-01 pinned public Q0 全空间切片的 stout / `expm` 逐步交叉核对

为把上节的小型 synthetic `2×3×2×2` 算法复核推进到真实 stored-link bytes，新增 [`spatial_stout_public_expm_diagnostic.py`](spatial_stout_public_expm_diagnostic.py) 与[public-byte 图文包](spatial_stout_public_expm_20261201_v1/README.md)。allow-listed reader 固定读取 LATTICE2025 Q0/282，SHA-256=`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`；取相邻 `t=10,11` 两片，每片均包含完整 `16³` 空间、全部三个 spatial directions，输入维度 `(4,16,16,16,2,3,3)`。source stored links 的 exact-dyadic Gram residual receipt 覆盖 `24,576/24,576` 条空间 links，`epsilon` outward upper=`3.113436260207099e−8`。

沿用现行 candidate 的 `rho=0.10`、5 次 simultaneous spatial updates，把 `np.roll`/Hermitian `eigh` 结果逐步对比 nested-coordinate staple + `scipy.linalg.expm` reference。每步比较所有 24,576 条输出链接，共 `122,880/122,880` link-step comparisons；step P/V/F/A=`5/5/0/0`。五步最大 link Frobenius 差由 `2.5886e−15` 增至 `6.0495e−15`，最大矩阵元差=`4.3921e−15`，均低于 `5e−12`；两路径的 temporal links 每步均精确保留。图左展示逐步误差与阈值，图右显示 temporal-link change 为零。报告 source snapshots **6/6**、artifact hashes **12/12** 匹配，CSV 使用 LF；脚本完整执行返回 0，`git diff --check` 通过。运行时 SciPy=`1.18.0`，仓库 pin=`1.18.1`。

该检查补上“独立坐标/矩阵指数 reference 只在 synthetic field 上运行”的局部缺口，说明两种独立实现对这份真实公开 link 数据上的 spatial stout 更新相符。输入自身 Gram residual 约 `3.11e−8`、determinant residual约 `1.56e−8`，是源数组存储误差；本报告没有把它们判为 `5e−12` 组残差通过，也不认证生产 exporter/kernel。两片时间片来自同一个 topology-selected Q0 gauge configuration，空间 stout 不跨时间切片，因此不得记为两个 independent samples 或 Markov blocks。Q0 仍不是目标 ordered `N_t=16` 链；没有目标四角 loop means、C lane MBB/coverage/`0.02` precision、F lane matched `N_t=16/32` matrices、q/h/x 污染界、正 reference-force 下界或 error budget。C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

下一步仍需获准的 production stout/exporter source 与同 estimator 的目标有序链；用相同 byte-boundary/coordinate protocol 做独立实现 review 后再导出 confirmation loops。F lane 继续等待 matched correlation matrices 和独立热/mixed contamination receipts；本节 public-byte 交叉核对不填生产分母，也不替代上述证据。

### 2026-12-01 外部高统计基态势能文献锚点：可作 sanity check，不能关生产门

核对了 Edwards、Heller 与 Klassen 的[原始论文](https://arxiv.org/abs/hep-lat/9711003)。论文模拟的是 quenched SU(3) Wilson plaquette action；表 1 给出 `β=6.0`、`16³×32`、`L=1.5 fm`、`N_cfg=4000`。作者从空间 APE-smeared Wilson loops 的有效能量 `V_t(r)=log[W(r,t)/W(r,t+1)]` 提取势能，经过 binning 后用 single-elimination jackknife，并对多组拟合窗口/时间片做模型系统变化。发表表格报告 `a√σ=0.2189(9)`、`r₀/a=5.369(9)`、`r₄/a=8.831(21)`、`r₆/a=10.89(3)`。

**对本任务的用处和边界：**这为 F 的 ground-state static-force 分析提供 exact-action/β/geometry 的外部方法学锚点，并证明相同几何上曾有高统计势能研究；可用于核对尺度、势能拟合窗口与 smearing 量级。公开论文表并未给出本任务所需逐配置 `U₀(2)`、`U₀(3)`、有序 trajectory/configuration IDs、source byte hashes、完整相关矩阵或 `N_t=16/32` matched pair。表中 string tension 与 Sommer scales 也不是 `U₀(3)-U₀(2)` 的直接测量；若从势能参数化推算该差，必须取得原始势能数据、参数协方差及 lattice-Coulomb 修正，不能把未经校准的 Cornell 连续导数当作离散力 reference。论文所述的 4,000 配置计数本身不构成 Markov-chain independence、覆盖或本项目 source provenance 收据。

辅助核对了[DESY Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html)：该历史清单列有另一组 `16³×32, β=6.0` 的 149 个 Kogut 配置，但没有 raw URL、IDs/checksums，且无法证明它与上述 4,000 配置势能研究或本项目数据相同。它是独立的数据追索线索，不得拼接为同一 chain。文字诊断：`published β=6 / 16³×32 force-scale study -> 4000-config metadata + (σ,r₀,r₄,r₆) only -> no paired U₀(2/3), raw IDs, matched Nt=16 -> F reference lead only; C finite-T Creutz receives no evidence -> keep both lanes abstained`。

**下一步：**若公开原始势能或 gauge archive 可取得，先绑定来源、许可、configuration IDs、trajectory spacing、action/β、geometry/BC、raw checksums 与 per-config potential/loop estimator；再验证它与本任务的 R convention、stout operator 和 jackknife/block procedure 是否可比。即使获得这份 `N_t=32` 势能链，它最多先用于 F 的外部 sanity check；仍须另有目标 `N_t=16` production source、paired `3×3` cross-correlator matrices、谱/thermal/mixed contamination receipts、positive-force simultaneous lower bound 与既定误差预算，才能进入 F gate。C 仍需要目标有限-T 同配置四角 loop means、ordered chain 及独立 MBB coverage。当前公开文献不改变 C/F 的 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 或 sealed-data 边界。

### 2026-12-01 exact `N_t=16` quenched SU(3) papers: new metadata leads, no raw Wilson package

新增核对两条几何匹配的历史文献线索。de Forcrand–Pepe [hep-lat/0008016](https://arxiv.org/abs/hep-lat/0008016) 报告 quenched SU(3) `beta=6.0, 16^4` 的 500 个配置；正文给出 Creutz-ratio 定义并展示 `Z3` center-projected 结果。Parrinello et al. [hep-lat/9605033](https://arxiv.org/abs/hep-lat/9605033) 报告 `beta=6.0, 16^4` 的 150 个配置，1000 sweeps thermalization、配置间隔 150 sweeps（每第六次 sweep 为 heat-bath），并在 Landau gauge 下分析 gluon Green functions。两篇均提供可追溯的参数元数据；在本轮检查的论文页、arXiv/CERN 条目和既有 JLDG/DESY 目录中，没有找到对应的 ordered per-configuration link bytes、trajectory IDs、checksums 或本项目所需 loop/matrix export。

**与两条 lane 的关系：**第一篇的中心投影曲线不是本合同的原始 SU(3) spatial-stout `chi(R=2,T=5)` 四个 loop means；如果没有原始未投影 links，不能由 `Z3` 数据反演这些量。第二篇的选定 Fourier-mode `A_mu(p)` 也不能替代完整 gauge-link snapshot。即便以后找回底层 links，仍要核验文件对应的 action/BC/ID、原始或可证明等价的 gauge transform、source chain 与独立性；C 还需同路径 `(W25,W26,W35,W36)` 及 MBB coverage/precision，F 还需 matched `N_t=16/32` `3x3` matrices、q/h/x/谱截断与正 reference-force 的同时界。

文字诊断：`paper reports exact geometry/config count -> no raw-link manifest in inspected public records -> do not substitute center-projected summary or selected A(p) -> C/F raw-source gate remains abstained`。metadata lead rows `2/2/0/0`；task-compatible raw-package intake `2/0/0/2`（planned/valid/failed/abstained）。这是有限范围检索结果，不是全球不存在的断言；没有下载数据、联系数据所有者或打开 sealed inputs。此项不增加物理 measurement denominator，C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**下一步与停止条件：**下一位执行者只需查这两篇论文的公开 supplemental/data links 或对应 archive manifest；若目录中没有逐配置 link payload 和 IDs，就停止追这两条文献，转向新的公开 ensemble 或获准 source receipt。发现文件名或参数相似仍不够，必须先逐项核对 geometry、action、BC、ordered IDs、hash、split 与许可，再进入现有 stout/loop 或 F producer→reader。不要重跑这些论文上的 synthetic coverage，也不要用发表曲线填充任何 P/V/F/A 物理分母。

### 2026-12-01 C-lane 可用的高统计 `N_t=16` 文献候选：原始链接尚不可取

Boucaud 等人的[原始论文](https://arxiv.org/abs/hep-lat/0506031)报告 quenched SU(3) Wilson action、`16^4`、`beta=6.0`、1000 个配置；丢弃 10,000 lattice updates 后，16⁴ 配置每 100 sweeps 取样，并用 Landau gauge 研究 ghost propagator。它在几何、耦合、纯规范作用量和统计量上，是潜在 C-lane calibration source 的强 metadata lead；如果完整 gauge links 仍可取得，Wilson loop 是 gauge invariant，可在同一 ordered path 上重新测空间 stout 的 `(W25,W26,W35,W36)`。

但本轮在论文和定向公开检索中没有找到 raw-link files、per-config IDs/checksums 或已输出的四角 loop means；ghost propagator 与 Landau-gauge summary 不能填 C source/coverage 分母。它也没有 matched `N_t=32` 的 `3x3` static-sector matrices，不能支持 F 的 thermal/mixed contamination 或正 force 下界。文字流：`16^4 beta6 1000-config article -> no gauge-link manifest found -> C quartet can be recomputed only if links are recovered; F matched-Nt matrix absent -> C/F gates abstain`。本节 metadata lead `1/1/0/0`，task-compatible raw-package intake `1/0/0/1`（planned/valid/failed/abstained）。它可能与其他 Landau-gauge 文章复用同一批 links，未见 IDs/hash 前不把论文计数相加或视为独立链。

**下一步：**仅查此论文的公开 supplementary/data link 或 manifest；无逐配置 links/IDs 时停止该文献线。文件一旦出现，先做 byte/provenance/BC/action 与链序校验，再由现有 producer→reader 输出四角同路径 C 输入；F 仍必须另有匹配的 `N_t=32` matrices、q/h/x 同时界、正 reference-force 和 coverage/error-budget receipts。原始输入未到位前 C/F 继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 1998/2005 exact-geometry Wilson source counts cannot be pooled

另查到 Becirevic 等人的[1998 年纯规范研究](https://arxiv.org/abs/hep-ph/9810322)报告 `beta=6.0, 16^4` 有 1000 configs，并采用 Metropolis/overrelaxation；2005 年 Boucaud 等人的[ghost-propagator 研究](https://arxiv.org/abs/hep-lat/0506031)也报告 `16^4, beta=6.0`、1000 configs，采用 heatbath/Creutz-overrelaxation。现有论文 metadata 没有 ordered IDs、同链映射或 raw hashes，因此不能判定样本重叠，也不能认定独立；不得把两个文献的计数相加来扩大 C 的 block denominator、Markov 覆盖证据或 F 的 matched-`N_t=16/32` source。

文字流：`two beta6 / 16^4 paper records -> no IDs/hash linkage -> no independent-chain claim or pooled denominator -> no same-path four-loop C data and no matched-Nt F matrices -> C/F remain abstained`。metadata-lineage screen `1/1/0/0`；可供本任务处理的 link/matrix package intake `1/0/0/1`（planned/valid/failed/abstained）。下一步仅在找到公开 archive manifest 后比较链身份；否则停止对这组文章重复检索。C 仍为 finite-T Creutz，F 仍为 ground-state static force；两 lane `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 DESY 纯规范高统计候选：C 可重测的理论候选，F 不满足 matched-volume 输入

Nakamura–Schierholz 的[2021 论文](https://arxiv.org/abs/2106.11369)报告 Wilson plaquette 纯 SU(3) `beta=6.0`、`16^4`、4,000 configs；其 2025 年[后续 gradient-flow 文章](https://link.springer.com/article/10.1140/epjc/s10052-025-14743-4)称 `16^4/24^4/32^4` 各 5,000 configs，并声明没有新数据。DESY PUBDB 记录的文件页只列论文 PDF；没有找到可供 reader 使用的 link bytes、ordered IDs、链间映射或 checksums。配置计数的 4,000/5,000 差异未解释，不得累加，也不能作为 block count 或独立 calibration evidence。

若 raw `16^4` links 以后可核验，它可能支持同配置 spatial-stout 四角 `(W25,W26,W35,W36)` 的 CPU/生产重测；但要进入 C 推断仍需有序链、MBB/coverage/precision 与 kernel review。该系列的 `16^4` 与 `32^4` 是整体几何不同，不能直接当作固定空间体积、仅改变 `N_t=16/32` 的 F matched pair；F 仍需合同规定的 `R={2,3}`、三裸算符 `3x3` matrices、matched spatial geometry、q/h/x contamination 与正力预算。文字流：`beta6 Wilson 16^4 metadata -> count conflict + no raw links/IDs -> C quartet only if package recovered; F matched-Nt pair absent -> both lanes abstain`。metadata discrepancy screen `1/1/0/0`，符合任务的 raw-link/matrix intake `1/0/0/1`；没有下载或读取 gauge payload。C/F 维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 Ohata–Suganuma 300-config `S16T16` 是新的 C source lead，不闭合数据门

核对了 Ohata–Suganuma 的[原始 PRD 论文](https://doi.org/10.1103/PhysRevD.103.054505)和 [APS article page](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.103.054505)。该文直接支持一组参数元数据：quenched SU(3)、standard plaquette action、`16^3×16, beta=6.0`、gauge-link periodic BC；生成 300 configurations，5000 sweeps 热化后每 500 sweeps 保存。文章后文称 KS-fermion propagator/local-condensate analysis 使用 100 configurations，但没有给出该分析子样本的 IDs，故不得把 300 或 100 直接当作有序 C blocks。其现有观测是 MA-gauge/chiral 研究，不是本合同同配置 spatial-stout `(W25,W26,W35,W36)` loops。

我检查的 APS article page 只展示论文、PDF 和 figures，没有找到逐配置 link bytes、manifest、IDs/checksums 或数据附件；这不证明其他 archive 不存在。它可作为新的 C exact-geometry candidate，若未来出现有许可、可核验的 raw links，可用现有 CPU stout/Creutz producer 重测四角；仍需独立 kernel review、ordered chain、MBB coverage 与 `0.02` precision receipt。论文中的 `32^3×32` ensemble 是 `beta=6.2`，不满足 F 所需同 `N_s=16^3, beta=6.0` 的 `N_t=32` matched arm；也没有 F 的 `3×3 C_ij`、正谱或 q/h/x 污染数据。因此 F 不从该论文增加任何 source evidence。

文字诊断：`S16T16 beta6 quenched plaquette metadata -> 300 generated / 100 analyzed, no IDs -> no raw-link manifest in inspected page -> C candidate only; C raw-package intake 1/0/0/1 -> F Nt32 arm mismatched beta/space extent and matrices absent -> F gate unchanged 1/0/0/1`。该 lead metadata denominator=`1/1/0/0`；生产数据、coverage、测量分母不增加。C 仍为 finite-T Creutz，F 仍为 ground-state static force；两 lane=`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 Ohata–Suganuma 论文组提供一对 matched-volume `N_t=16/32` 元数据候选

在 2021 年 exact `S16T16` 候选之外，又核对 Ohata–Suganuma 的 2022 年[原始 arXiv 论文](https://arxiv.org/abs/2207.13299)。该文明确报告 quenched SU(3)、standard plaquette action、`16^3×32, beta=6.0`、gauge-link periodic BC；生成 500 configurations，5000 sweeps 热化后每 500 sweeps 保存。它与 2021 年[PRD 103, 054505](https://doi.org/10.1103/PhysRevD.103.054505)中的 `16^3×16, beta=6.0` 组在空间体积、β、quenched 和 gauge action 元数据上匹配；后者报告生成 300 configurations、同样 5000 sweeps 热化/每 500 sweeps 保存，并在正文给出 pseudo-heat-bath 更新。故现在有一对**论文级、matched-volume/β/action 的候选来源**，可作为 F 的 `N_t=16/32` 数据搜索优先级最高的一条线。两组配置数不同；不把它们当成跨 `N_t` 配对样本，不假设共享 IDs、相同 updater 或同一链。

| 分支 | 文献支持的几何/作用量 | 论文报告配置数 | 当前缺口 |
|---|---|---:|---|
| `N_t=16` | quenched Wilson plaquette、`16^3×16`、`beta=6.0`、周期 link BC | 300 generated；局部 propagator analysis 另用 100 | raw link bytes、所用 100 个 ID、manifest/hash、同路径 `3×3 C_ij` |
| `N_t=32` | quenched Wilson plaquette、`16^3×32`、`beta=6.0`、周期 link BC | 500 generated | raw link bytes、updater 细节、ordered IDs、manifest/hash、同路径 `3×3 C_ij` |

2022 论文用 Coulomb-gauge/Wilson-clover hadron 与静态势分析，不提供本合同的三种裸算符、`R={2,3}` cross-correlator 矩阵或统一 stout loop 数据。此次检查的 arXiv/APS 论文页未提供可捕获的逐配置 link package、configuration IDs/checksums 或数据附件；这不证明其他 archive/获准存储不存在。两篇中都有 Wilson-loop/static-potential 讨论，也不能以其论文曲线代替 per-configuration matrices 或 F 的 q/h/x simultaneous envelope。

文字诊断：`2021 S16T16 metadata + 2022 S16T32 metadata -> spatial size/action/beta/link-BC match -> config IDs, updater equivalence and raw bytes absent -> do not pair/pool counts -> raw source intake 2/0/0/2 -> no matrix fit -> F remains GROUND_STATE_FORCE_UNCERTIFIED`。论文级 matched metadata screen=`2/2/0/0`；raw package intake=`2/0/0/2`；跨几何配置身份关系=`1/0/0/1`。这更新了候选清单，但不改变生产 evidence 分母、C finite-T Creutz 与 F ground-state force 两个 estimand，也不解封数据。若之后有可审 raw package，先分别验证两条链的 source/IDs/BC/action/updater 与许可；没有可证明的跨 ensemble identity 时按两个独立 Markov stream 处理，各自做 coverage/gap/TV 诊断，再对同一空间/核/归一化的矩阵联合传播 F 污染界。C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 C-lane SU(3) trace support 的有限精度扩展（条件 CPU screen）

新增 [`c_lane_finite_precision_support.py`](c_lane_finite_precision_support.py)、[图文情景报告](c_lane_finite_precision_support_20261201_v1/README.md) 与测试 [`test_wilson_c_lane_finite_precision_support.py`](../../tests/test_wilson_c_lane_finite_precision_support.py)。设一个已存储的 3×3 因子 `M` 满足统一上界 `||M†M−I||₂≤ε<1`，且主值行列式相位 `|arg det M|≤θ≤π`。右极分解给出 `||M−P||₂≤ε/(1+sqrt(1−ε))`；相位修正 `Q=exp(−i arg(det M)/3)P∈SU(3)` 再增加至多 `2 sin(θ/6)`，故 `d=ε/(1+sqrt(1−ε))+2sin(θ/6)`。同一界适用于 `M†`。逐因子替换得到长度 `ℓ` 路径界 `ηℓ=(1+d)^ℓ−1`；四角路径长度为 `W25/W26/W35/W36=(14,16,16,18)`。再加独立向外包住的 product/trace/normalization 算术误差 `ηarith` 后，精确归一化实迹计算值的条件支持为 `[-1/2−ηℓ−ηarith, 1+ηℓ+ηarith]`。

图左显示 `θ=0` 时 `ηℓ` 随 Gram-defect 的增长；图右固定 `ε=10⁻⁶` 显示 phase bound 的贡献，并标出 `ε=0, θ=π` 的负控。`ε=10⁻⁶, θ=10⁻⁶` 时最长 `W36` 的因子-only `η≈1.5×10⁻⁵`；这只是给定假设上界后的公式输出，不是实际 link residual。情景表 planned/valid/failed/abstained=`196/196/0/0`；物理 link receipt=`1/0/0/1`。定向测试 **10 passed**，包含 Gram-only 不足的 determinant-phase 负控、长度单调性、正均值转移和 log floor 弃权。

可接入的语义有两种，不能混用：①若所报告的是有限精度 producer 本身的 loop，Markov/support 备选路线必须用扩展后的逐角支持重新计算 projection 与平方矩；②若目标是 canonical loop，已有同路径、同时覆盖的 computed-mean box `[l_i,u_i]` 可在逐点 deterministic `|Wcomputed−Wcanonical|≤η_i` receipt 下扩成 `[l_i−η_i,u_i+η_i]`，这是同一覆盖事件的蕴含，不额外支付 alpha 或 TV；扩展后每个均值下端必须严格大于零再取对数。主选 paired MBB 及其独立 coverage receipt 保持原状。不能把两个分别覆盖的随机区间取交或择窄，除非预先给出联合覆盖账。

**不能误读的边界：**极分解比较到的是构造出的 `Q_i`，不保证它等于合同所指 canonical spatial-stout 输出；一个错误但精确酉的 kernel 可有 `η=0`，仍测错 observable。要用于 canonical estimator，必须另有绑定同一 source bytes 与 reviewed kernel 的逐因子误差证书，或证明 canonical factors 到 `Q_i` 的复合误差界。`ε,θ` 必须覆盖全部生产 temporal/post-stout factors 与完整测量规则，不能以 Q0 或几个公开配置的观察最大值代替统一上界；浮点乘积、迹和平均误差也必须另行 outward-bound。当前屏仅实现条件 helper，未扩展主 MBB reader/evaluator，也不改变 C finite-`T` Creutz、F ground-state-force 两条 lane 的门限或数据状态。下一步只有在获准的 `N_t=16` source 与 kernel receipt 到位后，才将 outward support 接入对应 reader 并用四角 positive mean boxes 重算 `.02` 精度；此前 C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 F-lane 四时正谱矩的完整 Hausdorff 可行性候选

现有 `T=4..7` force helper 只检查矩阵 PSD 必要条件；`NOT_DISPROVED_BY_HAUSDORFF_TEST` 不能解释成存在一个正谱。下一条值得实现的 CPU 方法是对每个半径固定候选 ground node `x=exp(-U0)∈(0,1]` 和 `T=4` 归一化 ground weight `w>0`，定义

```text
m_j = C(R,T=4+j)/C(R,T=4),   j=0,1,2,3
nu_j = m_j - w*x^j
A(nu) = [[nu0,nu1],[nu1,nu2]]
B(nu) = [[nu1,nu2],[nu2,nu3]]
```

余下激发态是支撑于 `[0,x]` 的正测度。对固定 `x,w`，三阶截断 Hausdorff 定理要求 `A⪰0`、`B⪰0`、`xA-B⪰0`，并显式列出 `[nu2,nu3]^T∈Range(A)` 的 range 条件；见 [Curto–Fialkow (1991), Theorem 4.1（奇数阶截断 Hausdorff moment problem）](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)。在本问题 `x>0` 下，若 `0⪯B⪯xA`，则对 `z∈ker(A)` 有 `0<=z^T B z<=x z^T A z=0`，由 `B⪰0` 得 `Bz=0`；因此 `ker(A)⊆ker(B)`、`Range(B)⊆Range(A)`，而 `[nu2,nu3]^T` 是 B 的最后一列，range 条件由两个 PSD pencil 自动蕴含。若 `nu0=0`，PSD 夹逼也强制 `nu1=nu2=nu3=0`，对应零剩余测度。真正的算法缺口不是另做秩亏 range 分支，而是区间盒中多项式约束的联合可行性认证。

若现有 `q_U(T=5)` 定义为 T=5 的 excited/ground 比上界，则还要联合施加 `m_1 <= (1+q_U) w x`；`w` 必须为正，并按同一 T=4 normalization 定义。对固定 `x`，moment-box 变量和 `w` 进入 PSD pencils/该不等式是仿射约束，可形成小型 SDP feasibility screen。对 exact `x>0` 点，range 条件由 PSD sandwich 推出，无需单独秩亏分支；对有宽度的 joint moment/`(x,w)` box，逐项 interval pass 仍不证明共同可行。要排除一个 `x` 区间，需对整个 joint moment confidence set 给出 directed infeasibility/dual certificate；所有未排除盒继续进入 ground-node outer interval。

#### CPU 方法已实现：必要条件的区间分支定界外包

新增 [`f_lane_hausdorff_node_outer.py`](f_lane_hausdorff_node_outer.py)，对 `(x,w)` 盒使用 `mpmath.iv` 向外区间算术。只在某个 `A`、`B`、`xA-B` 的对角元/行列式被证明严格为负，或 `m1-(1+q_U)wx` 被证明严格为正时，才排除整个盒。由 `w<=1` 推出的 `x>=m1_lower/(1+q_U)` 作为安全初始下界。盒预算耗尽时，所有未检查盒都并入 `outer_x_intervals`；输出另报 `budget_exhausted`、已检查数和 terminal-box 分母。range 条件对每个 exact `x>0` 可由 `0⪯B⪯xA` 推出，但逐项区间判定不能证明这些多项式约束在某个共同 `(x,w,m)` 点上同时可行；因此该结果仍只是**外包**，不能声称找到矩表示或物理静态力已认证。

历史定向测试（源码文件已于 2026-12-06 测试精简时删除）曾报告 **8 passed**；实现仍见 [`f_lane_hausdorff_node_outer.py`](f_lane_hausdorff_node_outer.py)；再用固定 seed `20261202`、40 组 2–5 点正谱混合做了外包保留 smoke，40/40 的最大节点都留在输出区间。该 smoke 只检查已知合成见证的包含性，不是覆盖率或一般性证明。PR #6 当时全仓 `python -m pytest -q tests` 为 **881 passed in 176.03 s**（历史运行记录）；当时另有 `py_compile` 与 `git diff --check` 通过。文字诊断如下：

```text
输入：C4..C7/C4 的 joint outward moment box + q_U(T=5)
  -> 区间候选盒 (x,w)，x=exp(-U0), 0<w<=1
  -> 通过必要 Hausdorff PSD 条件与 q_U 联合约束排除有反证的盒
  -> 盒尺寸达标时保留；预算耗尽时也保留所有未访问盒
  -> 对剩余 x 投影取并集，分别处理 R=2,3 后得到 U0 与 force 外包
  -> 仍须接上共同覆盖、matched-Nt、热/mixed 污染和独立链误差账本
```

合成双态回归取 `(x0,w0)=(0.8,0.7)`、激发态 `(0.3,0.3)`，精确点盒和相应 `q_U(T=5)` 下，已知 `x0=0.8` 被保留在外包 `[0.670,0.835]`；terminal boxes 为 `planned/证明排除/未决=51/28/23`。将 `max_boxes=1` 时外包扩为约 `[0.56,1]`，两个未访问盒都保留，验证预算截断不会缩窄集合。负控 `m=(0.5,0.2,0.1), q_U=0` 最终得到空的条件兼容集，5/5 terminal boxes 有必要条件反证。上述数值全是由测试内双态/不可能矩盒生成的算法自检，**没有读取 Wilson 生产数据，也不是覆盖率、谱污染或力误差测量**；每个结果仍标 `certified=false`、`physical_score=null`。

#### 仍未闭合的理论与生产门

这个 helper 只做“安全排除”，不做完整 Hausdorff 联合可行性判定。进一步收紧应对同一 `(x,w)` 与 joint moment box 加入经验证的 SDP/对偶不可行证书，或实现能覆盖输入盒的 interval feasibility contractor；对每个排除区间必须证明整个 joint moment confidence set uniform infeasibility，不能只测中心值。PSD sandwich 已覆盖 exact-point range 条件；秩接近奇异的数值不确定盒依旧不确定，应继续进入外包。

可审计流程：

```text
同 source 的 C4..C7 joint outward moment box + q_U(T=5) receipt
  -> 选候选 x 区间、w>0 -> residual moments nu0..nu3
  -> Hausdorff PSD pencils (imply exact-point range for x>0) + q_U inequality
  -> directed dual/interval infeasibility 才排除 x；未决 x 保留
  -> R=2,3 分别得 ground-node sets -> U0=-log(x) -> 离散 force outer interval
  -> 共同 alpha / matched-Nt / 热态、mixed、归一化、依赖与污染账本 -> primary force gate
```

当前数值仍只来自 synthetic caller box；真实 `C4..C7` joint coverage、T=5 `q_U` 覆盖所有遗漏态、正谱/transfer convention、matched-`N_t` 修正、独立 Markov/gap/TV、热与 mixed contamination 均未解决。不得把 synthetic screen 作为物理测量。静态力仍为 `GROUND_STATE_FORCE_UNCERTIFIED`，C finite-T Creutz lane 不变，双 lane 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 F-lane 消去 ground weight 的一维矩外包

现有 `(x,w)` B&B 对每个候选都拆分一个可解析消去的基态权重。令 `x=exp(-U0)∈(0,1]`、`m=(1,m1,m2,m3)` 为 `C(T=4+j)/C(T=4)` 的四个归一化矩、`w` 为 `T=4` 归一化基态权重；`q=q_U(T=5)` 是 T=5 激发/基态比的上界。定义

```text
A_m = [[1,m1],[m1,m2]],  B_m = [[m1,m2],[m2,m3]],  v=(1,x)
A = A_m - w v v^T
B = B_m - w x v v^T
C = x A - B = x A_m - B_m
```

`q` 约束 `m1 <= (1+q)wx`，故 `w>=w_min=m1/[(1+q)x]`。随 `w` 增大，`B` 在 Loewner 序下只会减小；而 `C` 中基态原子精确相消。对每个 exact `(m,x)`，存在可行 `w` 等价于在 `w_min` 检查 `B(w_min)⪰0` 与 `C⪰0`；`C00=x-m1>=0` 同时保证 `w_min<=1`。`C` 的三个必要主子式为 `x-m1`、`xm2-m3` 和 `(x-m1)(xm2-m3)-(xm1-m2)^2`。当 `q>0` 时，`B(w_min)` 的行列式化为

```text
(m1*x-m2)^2 <= q*(m1*m3-m2^2),
B11 = m3 - m1*x^2/(1+q) >= 0.
```

因此由 tilted variance 可得一维上界 `x <= m2/m1 + sqrt(q*(m1*m3-m2^2)/m1^2)`；支撑关系还给安全下界 `x >= max(m1,m2/m1,m3/m2)`（分母区间触及零时不使用最后一项）。`q=0` 不除以零：`B00=0` 的 PSD 要求 `m2=m1*x`，并与 `B11>=0`、`C11>=0` 联合检查，精确点上强制单个正节点关系。对非零宽度 joint moment box，以上都只作向外区间必要条件；仅整盒严格违反条件时剪除，未决盒和预算停止时的待处理区间都保留。

新增 [`f_lane_hausdorff_node_reduced.py`](f_lane_hausdorff_node_reduced.py)，以 `mpmath.iv` 对一维 `x` 做保守投影，并把结果明确标成 `CONDITIONAL_OUTER_NODE_SET`、`certified=false`。相较旧二维方法，双态 fixture 的真值 `x=.75` 仍在两种外包中；新外包约为 `[.7375,.7500]`，旧外包约为 `[.6387,.7754]`。固定 seed `20261202` 的 16 个 2–5 节点 dyadic 正谱，取精确点盒和宽度 `2^-13` 的盒，共 **32/32** 已知最大节点都被新旧外包保留。`max_boxes=1` 的新 helper 返回整个尚未检查区间，不会因预算截断而变窄。q=0 单节点控制保留真节点，不一致双矩控制空集弃权。

历史定向测试源码已于 2026-12-06 测试精简时删除；当时与旧二维 helper 测试共报告 **17 passed in 1.46s**，实现仍见 [`f_lane_hausdorff_node_reduced.py`](f_lane_hausdorff_node_reduced.py)；同一 PR #6 worktree 当时完整 `python -m pytest -q tests` **909 passed in 182.75s**（历史运行记录），当时 `py_compile` 与 `git diff --check` 通过。文字流程：

```text
同源 C4..C7/C4 joint outward box + q_U(T=5)
  -> 用 w_min 消去 ground overlap；计算支撑/PSD necessary intervals
  -> directed interval 证明整段 infeasible 才剪 x
  -> 保留可行候选及所有未决/预算未访问区间 -> R=2,3 的 U0 外包
  -> 仍须共同覆盖、q_U 全遗漏态覆盖、matched-Nt 热/mixed 项与力单位误差预算
```

这消去了一个 CPU 算法维度，但没有证明宽 moment box 中存在共同的 `(x,m,w)` 可行点，也没有缩窄 production confidence set。C 主 lane 仍是有限温 `stout rho=.10, n=5, R=2, T=5` Creutz；F 主 estimand 仍是 `R_mid=2.5` 绝对 stout ground-state 离散静态力。当前 test fixture 不读 C4..C7 生产矩、谱/q receipt 或 gauge links；真实共同覆盖、遗漏态 q bound、正谱 convention、Markov/TV、matched-`N_t` 热污染与正 reference-force 界仍须独立证据。双 lane 维持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-02 公共 archive 元数据筛查：C/F 所需的 Wilson-loop 输入

核对[JLDG/ILDG dataset registry](https://www.jldg.org/ildg-data/)与[DESY Shared Lattices historical index](https://www.desy.de/user/projects/Lattice/SharedData.html)：前者展示的 ensembles 为 full-QCD/improved-action 系列并注明 VO access route；后者列有 quenched Wilson β=6.0 的 16³×24 与 16³×32 metadata，但没有列出目标 C lane 的 Nt=16 raw package，也没有逐配置 links、ordered IDs 或 hashes。DESY 的 Nt=32 条目最多是 F matched-pair 的 metadata lead；它本身既不是所需同 spatial/action/updater 的 Nt=16/32 双包，也不含本合同要求的 3×3 C_ij(R,T) matrices、q/h/x receipts。

文字流：JLDG registry → no listed quenched Wilson β=6 Nt=16 raw-link package；DESY index → β=6 Nt=24/32 metadata, possible Nt=32 lead, but no raw payload/IDs or matched Nt=16 arm → C raw-source intake planned/valid/failed/abstained = 1/0/0/1 → F matched-pair package intake planned/valid/failed/abstained = 1/0/0/1 → no loop/matrix fit; no MBB or force denominator added.

目录信息是来源页面直接支持的；“不满足当前 C/F package contract”由 geometry、action/role 和必需 payload 作出判断，不是关于全网 archive 的不存在断言。没有下载数据或联系所有者。若以后取得 Nt=32 package，先做 byte/provenance/IDs/BC/action/updater 核对；只有同合同 Nt=16 arm 与 matched source receipt 到位后才进入 F 联合污染分析。两 lane 保持 NOT_READY/UNCERTIFIED，F=GROUND_STATE_FORCE_UNCERTIFIED。


### 2026-12-02 对 β=6.0、`16^4` 论文线索的直接复核

公开[Nakamura–Schierholz 论文 v4](https://arxiv.org/abs/2106.11369)第 2 节明确报告 Wilson plaquette 纯 SU(3)、`β=6.0`、`16^4/24^4/32^4`；其中 `16^4` 写为 4,000 configs，另外两种几何各 5,000。其[2025 后续论文](https://doi.org/10.1140/epjc/s10052-025-14743-4)则将三个几何都称为 5,000 configs，并说明没有新数据集。统计数差异未解释；这两条文献记录不能按相同链、独立链或可配对样本处理。论文页没有逐配置 link bytes、ordered IDs、checksums 或本合同的 loop/matrix payload。

因此 `16^4` 是 C lane 几何/作用量层面的潜在 raw-source lead，不能作为已接入 gauge package；`32^4` 也改变了空间体积，不能充作 F 所需的 matched `16^3×32` arm。F 当前更贴近的 Nt=16/32 **论文级** matched-geometry 线索仍是前文 Ohata–Suganuma 两篇文章，但其 raw links、链身份和 `3×3 C_ij` 同路径矩阵仍未取得。文字流：`β6/16^4 paper -> metadata compatible, counts conflict -> no bytes/IDs/hash -> C has no same-path four-loop input; F has no matched-volume Nt32 matrix arm -> gates and denominators unchanged`。


### 2026-12-02 JLDG facet 的 C/F 几何筛查结果

直接调用[JLDG Faceted Navigation](https://www.jldg.org/facetnavi/) 页面内嵌的 QCDml facet/query API，得到以下当前目录计数：

| POST filter | ensemble 数 | 进一步元数据 |
|---|---:|---|
| `size=16/16/16/16` | 0 | C 目标几何没有列入当前 JLDG facet catalog |
| `size=16/16/16/32` | 61 | 其中 flavors facet 只有 `2`、`2+1` |
| 上项再加 `gluon=plaquetteGluonAction` | 10 | β facet 只有 `5.2, 5.25, 5.29, 7.2`；没有 quenched `β=6.0` 项 |

因此 JLDG 当前 catalog 没有 C 的 `16^4` QCDml record，也没有符合 F 的 quenched Wilson plaquette `16^3×32,β=6.0` record。该筛查限于 JLDG 的 facet catalog，不能证明别处没有原始数据；返回的是 QCDml ensemble metadata，不是 link files、ordered IDs/checksums 或 C 的四角 loops/F 的 `3×3 C_ij`。文字流程：`exact C/F geometry filters -> 0 target C records / no quenched beta-6 Nt32 record -> no raw links or loop matrices -> C/F source intake and denominators unchanged`。前述 DESY/Ohata 文献仍只是外部 metadata leads；两 lane 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`。


### 2026-12-02 NERSC benchmark lattices：几何吻合但作用量不符

[NERSC 公共 MILC_lattices 目录](https://portal.nersc.gov/project/m888/apex/MILC_lattices/)有 16⁴ 和 16³×32 文件，其 [README](https://portal.nersc.gov/project/m888/apex/MILC_lattices/README)说明它们是 Crossroads/NERSC-9 benchmark restart lattices。只读 [16⁴](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x16.chklat.info) 和 [16³×32 metadata](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x32.chklat.info) 显示二者均是 Symanzik 1×1+1×2+1×1×1 gauge action、HISQ dynamical quark loops、β₁₁=6.3、2+1 flavors。

几何表面上对应 C 的 `16^4` 和 F 的 `16^3×32`，但 action/flavor/coupling 都与目标 quenched Wilson β=6.0 不符。不得用于四角 finite-T Creutz、matched Nt pair 或 ground-state-force contamination fit。只读取 566/567-byte metadata，未下载 18/36 MB binary files；无 raw-loop、ordered-chain 或有效 source-denominator 增量。

### 2026-12-02 CCS/LQA 历史 CP-PACS 目录不满足 Wilson C/F raw-input contract

CCS 的[当前数据库索引](https://www2.ccs.tsukuba.ac.jp/ccs/databases/index-e.html)将 Lattice QCD Archive 指向 JLDG。可读的[历史 LQA 报告](https://www2.ccs.tsukuba.ac.jp/projects/ILFTNet/kyoten06.pdf#page=39)中，CP-PACS Table 12 是 N_f=2 full-QCD、RG-improved Iwasaki gauge + tadpole-improved clover quark；其中 16³×32, β=1.95 与 C 的 quenched Wilson plaquette 16⁴, β=6.0 不符，也不是 F 需要的 quenched matched N_t=16/32 配对。报告第 41 页的旧 archive 截图列 LQA-ensemble-16 / 788 configurations，但没有给该 ID 的 QCDml 参数或与参数表行的绑定；ID 后缀不是可用的几何证据。该截图也没有 loop arrays、3×3 cross-correlator matrices、ordered chain IDs 或 checksums。

文字流程：LQA screenshot: ensemble-16 / 788 → 历史 CP-PACS N_f=2 Iwasaki/clover metadata → C/F action、flavor、几何合同不符且 ID 参数映射缺失 → 无四角 Creutz loops / matched-N_t matrices / raw IDs+hash → C/F source intake 1/0/0/1 → ABSTAIN。本次 metadata lead screen 1/1/0/0；C finite-T Creutz 与 F absolute ground-state force 的 production denominator、coverage、污染界和误差预算均不变。继续保持 C/F NOT_READY/UNCERTIFIED、F=GROUND_STATE_FORCE_UNCERTIFIED、physical_score=null。

下一位执行者停止复查这张历史截图。只有 JLDG 当前 QCDml XML/LFN、明确许可、逐配置 manifest/checksums 和所需 raw loop/matrix payload 到位，才重新判定；否则继续沿既有 quenched Wilson 16⁴/16³×32, β=6 source leads 检索，不将 full-QCD 截图或配置计数当作配对样本。

### 2026-12-02 JLDG 当前 CP-PACS Nt=32 条目对 Wilson F-lane 的排除核验

[JLDG inventory](https://www.jldg.org/ildg-data/index.html)当前列七组 full-QCD 数据；[CP-PACS N_f=2 页面](https://www.jldg.org/ildg-data/CPPACSconfig.html)给出 RG-improved gauge + mean-field improved clover、HMC 生成，并列 β=1.95、16³×32、c_SW=1.53；κ=.1400 的 A/B series 各 294/305 configs。它与 F 的空间尺寸及 N_t=32 有表面几何重合，但它是 dynamical full-QCD、改进作用量，页面未列匹配的 quenched N_t=16 arm、stout/identity 3×3 matrices、共同配置 IDs 或 q/h/x 污染量。故不能作当前 F 的 matched quenched pair；也不符合 C 的 16⁴、β=6.0 finite-T Creutz 输入。旧 LQA 的 788 计数不与当前 A/B series 绑定。

文字流程：CP-PACS 16³×32 metadata → N_f=2 / RG-improved-clover / β=1.95 → F matched quenched Nt16/32 与 C 的 16⁴ β6 条件均不满足 → 无目标 loops/matrices/IDs/污染收据 → C/F source intake 1/0/0/1；production denominators 与状态不变。


### 2026-12-02 Zenodo qcdML 公开数据的 C/F geometry 交叉筛查

在已记录的 [Zenodo `ens_004_selected`](https://zenodo.org/records/17494830) 之外，又核对了 [Zenodo `ens_001`](https://zenodo.org/records/15018324) 页面和 REST API 搜索结果。`ens_001` 元数据为 quenched plaquette `beta=6.0`、`8^3×16`，文件标注 22.6 GB、CC BY 4.0；algorithm 字段写 `SU(2) heat bath`，此处只视为生成算法元数据。它的空间几何不满足 C 的 `16^4` 或 F 的固定 `16^3` matched pair。`ens_004_selected` 是 `16^3×32`、QCDml `plaquetteGluonAction beta=6.0`（该 schema 项定义 Wilson plaquette）、HMC/OMF4 的 selected-for-ML 子集；Zenodo 页面给出 755,005,440-byte tar 与 CC BY 4.0。页面本身没有配置数、ordered IDs、边界条件或 Nt=16 配对映射；后续 Range 诊断只从 tar 头部读到十个具名 `.pt` 文件，详见 [有限 Range 诊断](zenodo_ens004_selected_range_diagnostic_20261202.md)。

因此，`ens_004_selected` 是一个 metadata 与十个选取文件名均已核对的 F-lane `N_t=32` **selected-data lead**，不是已核验的有序链；有限抽样显示其中一份文件的张量形状/部分链接符合预期 SU(3) 结构，但没有完成全包校验或完整数据验证。它不含本合同的 `R={2,3}`、identity/APE/stout `3×3 C_ij`、共同谱、q/h/x simultaneous receipts；没有 compatible `N_t=16` source 时不能作 matched pair。`ens_001` 的 `8^3×16` 即便 temporal extent 是 16，也不是 C 的 `16^4` gauge geometry 或 F 的 `16^3×16` spatial volume。Zenodo API 本次 `rqcd qcdML` 查询返回 8 项，当前只识别出以上两个 gauge-data records；对 `ens_002/ens_003/ens_005` 的字面查询未命中。这是有界 catalog search，不是“公开世界不存在其它数据”的断言。

文字流程：`Zenodo qcdML records -> ens_001: 8^3x16, beta6; ens_004_selected: ML-selected 16^3x32, beta6 -> C target Nt16 four-loop package absent; F target Nt16/32 matched matrices and IDs absent -> C exact-source intake=1/0/0/1; F matched-pair intake=1/0/0/1 -> no measurement denominator change`。metadata lead screen=`2/2/0/0`。后续对 `ens_004_selected` 做了有界 Range/头部/128-link 抽样检查，但没有完成全包下载或 MD5、没有生成 raw `C_ij`、loop mean、MBB、coverage 或 force evidence。

### 2026-12-02 `ens_004_selected` 有界 tar/张量 Range 诊断

为了判断这个 lead 是否能作为可重复的 F parser/kernel fixture，对 Zenodo 文件执行了 HTTP Range 读取，没有将完整 755-MB archive 留在工作区。tar 头部显示十个 `.pt` 成员：`config_{282,329,300,472,180,420,402,399,587,591}.pt`，每个 tar 成员大小为 75,498,731 bytes；另有 973-byte `metadata.yml`。报告中的公开 `LATTICE2025` reproduction repo 单独列出 `282/329/472/591` 分别作 `Q=0/4/2/8` 测试配置，说明这些具名文件是按拓扑扇区选出的开发样本，不应当作连续、代表性的 Markov-chain 序列。tar 内 `config_282.pt` 的 ZIP 元数据包含 `data.pkl`、`byteorder`、`data/0`、`version` 与 serialization ID；对 pickle 仅用非执行式 `pickletools` 检视。其 tensor metadata 为 `ComplexDoubleStorage` 与 shape `(4,16,16,16,32,3,3)`。

从该文件只抽查 `x=y=z=0`、`t=0..31`、四个方向共 128 个链接矩阵：最大 `||U†U-I||_F=1.2562e-11`，最大 `|det(U)-1|=9.9064e-12`。这是抽样 SU(3) 结构 sanity check，不是 524,288 个链接的完整检验，也不是 plaquette、Wilson loop、链平衡或 physics validation。读取 tar/ZIP headers 与这些链接数据总计使用有界 Range 请求；另一个慢速顺序下载在约 16 MiB 后停止，临时文件已删。未得到或验证 Zenodo 页面 MD5 `dd7812a832c7b1101195a8210ad2fc9e`，未执行 pickle、未保存 payload、未访问 sealed input。

### 2026-12-04 Zenodo 单成员定位与完整性请求

重新读取 [Zenodo record 17494830](https://zenodo.org/records/17494830) 的公开 API metadata，确认许可 `CC BY 4.0`、tar 长度 `755,005,440` bytes，页面摘要仍为 `md5:dd7812a832c7b1101195a8210ad2fc9e`。`Range: bytes=0-32767` 返回 `206` 且 `Content-Range: bytes 0-32767/755005440`；tar 头将 `ens_004_selected/config_282.pt` 定位为 payload offset `1024`、长度 `75,498,731` bytes。随后对该完整成员发起范围请求 `bytes=1024-75499754`，远端传输持续限速/停滞；约两分钟后中断，未取得完整 body，故**没有成员 SHA-256，也没有验证 archive MD5**。没有写入临时文件或覆盖本地 ignored 输入。

文字诊断：`Zenodo license/manifest -> valid tar header + config_282 member offset/size -> full-member range incomplete -> member digest unverified -> selected-data lead only; no ordered chain, BC, Nt16 match, 3x3 matrices, or physical denominator`。可继续复用已有 GitHub `Q0.pt` 的 pinned-hash parser/plaquette/identity-loop development report；本次 Zenodo archive 交叉校验未完成，不可把 GitHub convenience-file hash 当作 tar member receipt，也不改变 F 或 C gate。

文字诊断：

```text
Zenodo record: quenched / 16^3x32 / plaquetteGluonAction beta=6 / HMC metadata
  -> CC-BY tar: ten selected config filenames + metadata.yml (not a full-chain manifest)
  -> config_282 header: complex-double tensor (4,16,16,16,32,3,3)
  -> 128 sampled link matrices: SU(3) residuals ~1e-11
  -> parser/kernel development fixture is plausible after full-file hash + parser review
  -> selected topological-sector files do not establish chain order, BC, independence,
     matched Nt=16 arm, target 3x3 loops, or F contamination bounds
  -> no physical source denominator / force / C_ij / coverage increment
```

可继续的工作是用这类公开文件做**单配置 CPU parser 与 loop-convention 的开发 smoke diagnostic**：先下载单个具名文件并核对 Zenodo archive manifest/许可，记录格式 parser、维度顺序、周期索引假设和单位矩阵/plaquette convention，再生成一张单配置逐向 plaquette histogram 或纯文本 residual 摘要；不得把它送入 F 的统计估计、与 Nt16 配对或声称代表物理链。若完整文件哈希、BC、维度/索引约定无法确认，就把产物标记为开发夹具且停止物理解释。F/C 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 C-lane ratio-of-means 与配对不变性的 dyadic regression proposal

当前 C 主估计量仍按同一配置/同一 MBB draw 对四角分别求均值，再计算
`chi(2,5)=-log(W36)-log(W25)+log(W35)+log(W26)`；不能先逐配置算 Creutz 后再平均。建议加入不依赖 gauge data 的精确 dyadic fixture，corner 顺序固定为 `(W25,W26,W35,W36)`，两行取
`(.5,.25,.375,.09375)` 与 `(.75,.375,.5,.25)`。两行先均值后代入得到 `log(14/11)`；逐行 Creutz 后平均得到 `log(2)/2`，形成能抓住聚合顺序错误的负控。再对每个角按可分离的正因子 `a_R b_T` 变换，复用同一组 paired MBB index rows；精确 ratio 对这类因子不变，故每个 draw 的 Creutz 差应为零、符号分类一致。改动任一角的因子应破坏这一不变性，确认负控有效。

诊断输出应逐 draw 保存四角 sampled means、exact-dyadic positive/sign class、primary ratio-of-means 值、错误 mean-of-log 值、差值和共同 MBB index hash；摘要列出全部 planned/valid/failed/abstained draw 数。测试输入是两行、两种因子变换和单角篡改，图可用一张逐 draw `delta chi` 点图，文本至少标出 `log(14/11)`、`log(2)/2` 与零差异判据。它只检验 estimator wiring、corner order、ratio/log 聚合和配对重采样约定，不校准 MBB coverage，也不改变有限温 Creutz primary 或 `.02` 半宽门；真实 loop bytes、source dependence 与覆盖校准依然未就绪。

### 2026-12-02 F-lane 一维 Hausdorff 外包的可验 rational PSD dual certificate

在现有 `f_lane_hausdorff_node_reduced.py` 的安全 necessary-condition 外包上，可增加可选的严格剪枝证书。对固定 `q>0` 与 moment box，令
`B_min = B_m - m1/(1+q) vv^T`、`C=x A_m-B_m`、`v=(1,x)`。任何真实兼容节点都必须满足 `B_min⪰0` 且 `C⪰0`。候选 rational PSD 矩阵 `Z_B,Z_C` 若满足
`max_{x∈I,m∈box} [<Z_B,B_min>+<Z_C,C>] < 0`，则该整个 `(x,m)` 区域不可能含合法节点，可以安全排除。`Z` 可由数值 SDP 或有限字典 proposer 给出；当前 reader 接受精确有理对称 `2×2` 矩阵并直接以主子式验证 PSD，Gram/Cholesky 只是候选编码方式，不是 reader 的输入限制。reader 独立精确复核 PSD 与严格负上界；浮点 solver 的“infeasible”标签不能作为证书。

对固定 `x` 目标关于 `(m1,m2,m3)` 仿射，故只需检查矩盒八角；每个角上关于 `x` 至多二次，可用有理数精确检查区间端点及其内部驻点来求最大值。若任一角上界非严格为负、输入区间不是已绑定的有理/dyadic 端点、Gram 证书不 PSD 或预算耗尽，则不剪除对应 `x` 区间并保留在外包中。回归要包含：已知正谱 ground node 必须保留；已知不可能矩盒可被证书排除；轻微伪造的 `Z`、负特征值/非对称矩阵和最大 pairing `>=0` 均被拒；预算截断仍返回包含全部未决节点的外包。文字图输出 `joint C4..C7 box -> rational dual candidate -> exact PSD/max check -> certified exclusion | unresolved retained -> R=2,3 force hull`，并列出 certificate/undecided/budget-stop 分母。此证书仅收紧数学外包；真实矩阵的共同覆盖、遗漏态 `q/h/x` 界、matched-`N_t` 热污染、正 reference-force 下界与误差预算仍是独立生产门。

下一位执行者不应为这次 catalog search 下载两个 archive。若未来要将 `ens_004_selected` 用作 Nt32 code-development fixture，需先有具体可复核问题；并且必须按 selected subset 处理，不声称它是有序/代表性 Markov chain。进入 F primary 前仍要取得匹配空间体积、action/source identity 的 Nt16/32 arm、完整 `3×3 C_ij`、q/h/x 污染界、正 reference-force simultaneous lower bound 和已冻结误差预算。C lane 继续 finite-T Creutz，F lane 继续 ground-state absolute static force；状态保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。
### 2026-12-02 SESAM/TχL 论文中的 quenched `16^4, beta=6.0` 计数核对

核对了 SESAM/TχL 原始论文 [arXiv:hep-lat/0102002](https://arxiv.org/abs/hep-lat/0102002) 的 Table I 与采样说明。直接支持的 quenched 元数据是 `L_sigma=16`、`beta=6.0`、`n_meas=320`、每 `10` 条 trajectory 测一次，表列拓扑荷 `tau_int=35`（该文说明表中无误差的 `tau_int` 是 lower estimate）。正文明确这行对应 `16^4` quenched reference；同一段中的 `4,000–5,000` 是 `beta=5.6` dynamical ensembles 每个 κ 的热化 HMC trajectory 数，不是此 `beta=6.0` quenched 样本数。这里的 `tau_int` 是拓扑荷诊断，不是本任务 Wilson-loop/Creutz estimator 的自相关或 block 独立性收据。

因此，这是一条比此前泛化 `16^4, beta=6.0` 文献记录更可审的 **C-lane gauge-source metadata lead**，并纠正了不得把 `4,000–5,000` 当成其 quenched 配置数的计数误读。它不提供逐配置 gauge-link bytes、ordered IDs/trajectory 清单或本合同四个 spatial-stout loop series；论文的 320 个拓扑荷测量也不能替代这些对象。对 F 来说它至多是一个几何/β/action 元数据上的 `N_t=16` 单臂候选；没有匹配的 `N_t=32` source、`3×3 C_ij` 矩阵及 q/h/x contamination receipts，不能构成配对证据。

文字诊断：`primary paper Table I -> quenched 16^4 beta6: 320 Q measurements / stride 10 / tau_int lower estimate 35 -> 4000-5000 belongs to beta5.6 dynamical kappa runs -> exact C geometry candidate, but no raw links or target loop bytes -> C raw-source intake=1/0/0/1; F matched-pair intake=1/0/0/1 -> no measurement denominator change`。此处 metadata lead screen=`1/1/0/0`；不得把 320 当作 320 个独立 macroblocks 或 Wilson loops。

若后续找到这组历史 links，先核许可与 source identity，取得 ordered trajectory/configuration IDs、manifest/checksums、action/BC/gauge-group/normalization，并检查它与论文 Table I 的 `320` 项是否一一对应；随后从原 links 重算合同规定四角 loops，再用每配置 paired Creutz quantities 做依赖诊断、MBB/coverage 与 precision 校准。缺任一项就记具体失败字段并 abstain；不从论文表格反推出原始 loops。对 F 还须另找同 spatial volume、action、β 与来源合同一致的 `N_t=32` arm，并独立完成联合谱及污染/误差预算。当前 C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。
### 2026-12-02 C-lane v4：精确均值正值分类与 planned-draw 最坏补全

审查 v3 读入顺序时发现一个会改变 log-valid mask 的数值漏洞：先用 NumPy binary64 mean 与 `mean-eta>0` 分类，再将 scalar `analysis_arithmetic_error_upper` 加到最终 log 区间，并不能证明均值的真实符号。合成反例直接复现：`[0.5,-2^-55,-0.5,2^-55]` 的 stored-dyadic 精确均值为 0，而 `numpy.mean` 返回 `2^-57>0`；相反 `[0.5,2^-55,-0.5]` 的精确均值为正，`numpy.mean` 返回 0。旧逻辑分别可能把未定义的 log 当有效、把可表示正均值误当失败。

现已加入 exact-dyadic enclosure：把每个 binary64 sample 写成共同二次幂分母下的整数单位，按同一 bootstrap index row 精确整数求和，再向外舍入精确均值端点；用精确有理运算按 `eta_c` 扩成 canonical interval。所有 `lo_c>0` 才为 definite-valid；任一 `hi_c<=0` 为 definite-invalid；其余为 sign-ambiguous。任何 point 或 draw 处于 ambiguous 都 fail closed。对于其余 invalid/failed slots，v4 线性 quantile 继续使用全部计划 `B` 个位置：lower 端以 `-inf` 补无效值，upper 端以 `+inf` 补，无效比例 `<=1%`、`alpha_C=.025`、block-length hull 和 half-width `.02` 门限未变。线性插值对 binary64 rank 取值后用精确有理权重计算，再向外转回 binary64。v4 receipt SHA 绑定均值包含、sign policy 与 quantile-completion policy；v4 summary 另外记录 `definite_invalid_draws` 与 `ambiguous_draws`，当前 reader 复核同 snapshot 的全部字段。

图文诊断（路径为左到右；仅方法/合成 CPU，不是物理样本）：

```text
captured binary64 loop samples + same MBB indices
  -> exact dyadic integer sum / exact n
  -> outward raw-mean interval
  -> expand by source-bound eta_c
  -> all lower > 0: definite-valid; any upper <= 0: definite-invalid;
     otherwise: ambiguous -> abstain
  -> same paired signed-log bounds per definite-valid draw
  -> retain planned B; invalid lower=-inf / upper=+inf
  -> outward linear quantiles at L=2,5,10 -> hull -> 1% / .02 gates
  -> snapshot summary mismatch or missing source/review receipt -> abstain
```

v4 production reader/summary/finite-precision receipt 只完成软件合同层升级。`66 passed` 覆盖精确零、浮点零但精确正、正/负/跨零 mean box、误差盒所有顶点、invalid slots 的计划分母插值、canonical snapshot summary 和 hash/policy 绑定。未读取 open D production package，也未读取 sealed split、未重跑 MBB panel、未启动 GPU/QUDA；这些测试不校准 Markov bootstrap coverage，也不证明外部的 `eta_c`/analysis error 真实或 uniform。继续缺少实际 canonical stout kernel/source receipts、独立分析误差审阅、gap/TV 或 dependence receipt 与覆盖校准，故 C finite-T Creutz、F ground-state absolute force 两 lane 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

后续执行者使用 v4 snapshot/receipt 结构即可；不要用 v3 saved summary、只用 valid-only quantile，或把 ambiguous rows 默认为 invalid 后继续计算 quantile。只有明确 source/reviewer 与依赖覆盖收据到位，才允许报告 interval gate；否则保留 `ABSTAIN`。

### 2026-12-02 NERSC 220-config static-potential paper cross-check

[Hasenfratz & Knechtli, hep-lat/0103029](https://arxiv.org/abs/hep-lat/0103029) 的 static-potential section 明确称其从 NERSC archive 使用 `220` 个 `16^3×32`、`β=6.0` Wilson-plaquette lattices，并在同一配置集比较 thin-link 与 HYP links 的势；论文将数据来源引到 Kilcup、Pekurovsky 与 Venkataraman, hep-lat/9609006。该论文报告单指数时间拟合、on/off-axis 势与 jackknife，并说明 thin-link 结果用 transversal APE smearing；这些描述可帮助定位历史测量的 observable/operator 家族，但不是当前 F lane 的目标四角 stout `3×3 C_ij(R,T)` 数据或其谱/污染 receipts。

这条记录与前文 Kilcup producer paper 的 `N_config=221` 相差一条，但没有配置 ID、archive manifest、trajectory list 或 checksum 可判定是 221 中的 220、不同抽样，还是不同来源；也不能由此证明其与 `OSU-Q60a` 的 80/100 条引用逐配置相同。[Alexandrou et al. 的 baryonic-loop 论文](https://arxiv.org/abs/hep-lat/0110115)也报告从 NERSC 使用 `220` 个 `16^3×32`、β=6.0 配置；它是表面参数吻合的另一条文献消费记录，身份仍未闭合，不能当作新的独立样本集。该文使用变分相关矩阵并报告其 baryonic ground-state 提取的激发态污染小于 `e^{-2}`；这只能作方法学参照，因 operator/channel 与本任务不同且没有目标 `3×3 C_ij` 数据，不能移植成 F lane 的污染上界。故 source-candidate labels 不增加；若统计文献消费记录则新增两条，所有 `N_cfg` 和 production denominator 均不变。

本次精确核对到 archive 名称线索：[Giusti et al.](https://www.sciencedirect.com/science/article/abs/pii/S0370269302022438) 报告曾从 Gauge Connection 取用 `80` 个 Wilson β=6.0、`16^3×32` 组态；另一篇论文明确称其取用的是 `OSU_Q60a` 的前 `54` 个组态 [hep-lat/0108007](https://arxiv.org/pdf/hep-lat/0108007#page=17)，另有论文报告该系列前 `80` 个组态 [hep-lat/0406019](https://arxiv.org/pdf/hep-lat/0406019#page=10)。这些材料只证明历史上有人从 NERSC Gauge Connection 取得过相应数据，不能证明 `54/80/100/220/221` 是同一配置列表的前缀、当前 catalog/LFN 仍在线，或已含本任务 `3×3 C_ij` 矩阵。下一次只按精确 series key `OSU_Q60a` 查询当前 catalog/LFN 并核对 manifest、完整有序 IDs、轨迹时钟和 checksums；服务不可达时需数据拥有方提供包。未拿到这些字节前不增加 source candidate、不改生产分母、不合并不同文献计数。

另有两篇论文直接给出 OSU 系列的参数指纹：[Zhang et al.](https://ctp.itp.ac.cn/EN/PDF/11321#page=2) 将标签写作 `OSU_Q6.0a`，说明它由 simple Wilson action 生成、pure gauge，并在表中列为 β=6.0、`16^3×32`、100 configs；[Green et al.](https://arxiv.org/pdf/1012.2353#page=3) 明确写出 `OSU_Q60a` 的 200 个 quenched β=6.00 Wilson `16^3×32` configs。参数吻合使它成为高特异性的 **F Nt=32 原始 gauge-source lead**，但点号不同的 series label 及 `100/200/54/80/220/221` 计数仍无 manifest/ordered IDs 可证明为同一列表或前缀，不能合并计数或宣称已取到文件。该 Nt=32 lead 不能代替 C 的 `16^4` calibration，也不能补 F 的 Nt=16 arm 或目标 `3×3` matrices；生产 intake 仍为 `NOT_COMPUTED`。

文字诊断：

```text
hep-lat/0103029 static-potential section -> NERSC / 220 / 16^3x32 / beta=6.0 / Wilson plaquette
  -> cites hep-lat/9609006 producer; thin-link + HYP potential, single-exponential time fits
hep-lat/0110115 -> another NERSC 220-config measurement at the same nominal geometry/coupling
  -> published producer record says 221; OSU-Q60a papers cite 80/100 prefixes
  -> no ordered IDs, manifest, checksums, or raw-link payload to establish subset/identity
  -> treat 220/221/80/100 as related unresolved bibliographic counts, never additive N_cfg
  -> historical potentials and HYP/baryonic operators do not supply target stout 3x3 C_ij,
     common spectrum, thermal/mixed-contamination bounds, or F error-budget receipts
  -> no source-gate increment; F=GROUND_STATE_FORCE_UNCERTIFIED; physical_score=null
```

### 2026-12-05 NERSC legacy catalog reachability boundary

历史 NERSC3 说明本地 ensemble 文件清单使用 `/nersc/api/files/<ensemble>` JSON 路由，且批量下载需要登录令牌；当前 NERSC Superfacility API 是另一套 `/api/v1.2` 服务，受保护操作还需登记 client/token。[NERSC3 API 描述](https://pos.sissa.it/187/427/pdf#page=6)、[当前 SF API 文档](https://docs.nersc.gov/services/sfapi/)。因此不能把当前 SF API 当作旧 Gauge Connection catalog，也不能只凭论文中的 `OSU_Q60a` 名称臆造 LFN。

本轮对 `http://qcd.nersc.gov/nersc/api/files/OSU_Q60a` 与 HTTPS 同路径作只读 HEAD，两次均在 DNS 阶段返回 curl code 6 `Could not resolve host`，没有收到 HTTP 响应、没有请求认证、没有获取任何配置文件。这只说明当前工作环境无法解析该主机，不证明服务或 HPSS payload 已删除。文字流：`historical series alias -> exact legacy JSON-list route -> local DNS unresolved / no HTTP receipt -> current LFN manifest NOT_COMPUTED -> next: authorized working catalog or data-owner manifest -> no production denominator change`。Wilson C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

后续执行者可将 `hep-lat/0103029 -> ref. [22] -> hep-lat/9609006` 与 `OSU-Q60a` archive label 作为同一性核查顺序；只有拿到现存可审 manifest/IDs 时才能确认包含关系。文献中的 HYP 或 APE 不能未经 operator-level 映射替代本合同的 spatial-stout kernel。若没有公开且授权可得的 raw package，就停止这一支的重复文献搜索并保留 identity unresolved；不下载 gated archive、不联系作者、不改 production denominator。

### 2026-12-02 Bielefeld 500-config Nt32 论文线索：gauge action 未报告

[Best et al., hep-lat/9710037](https://arxiv.org/abs/hep-lat/9710037) 报告其在 `16^3×32, β=6.0` 上生成了 500 个 quenched gauge configurations，并用 Wilson fermions 计算 π/ρ 结构函数矩阵元；致谢称数值计算运行于 Bielefeld 的 Quadrics parallel computers。该几何、β 和 quenched 元数据使它成为额外的 F `N_t=32` producer lead，但正文没有明确说明 **gauge action**、边界条件、配置输出格式、trajectory/update 间隔或存档 URL。Wilson fermions 是 valence fermion action 的描述，不能代替 gauge-action 字段，也不能据 `β=6.0` 静默假定 Wilson plaquette。

因此把它记录为 `additional Nt32 metadata lead=1, gauge action unresolved`，不并入上文三个 action/geometry-compatible candidate families；其 500 是发表的生成数量，不证明当下存在可取 raw files、500 个可用配置或独立链。该论文的 π/ρ matrix elements 也不是当前 F 所需的 static Wilson-loop `3×3 C_ij`、共同正谱或污染界。

文字诊断：

```text
hep-lat/9710037 -> generated 500 quenched configurations / 16^3x32 / beta=6.0
  -> Wilson fermions named for valence calculations; gauge action not stated in inspected text
  -> Bielefeld Quadrics acknowledgement; no archive URL, ordered IDs, update spacing,
     BC receipt, checksums, or raw gauge bytes located in this paper
  -> possible Nt32 producer lead, but action/identity/availability unresolved
  -> do not merge with Kilcup/OSU-Q60a or treat 500 as N_cfg
  -> no static-loop matrices or F contamination receipts; source gate and denominator unchanged
```

**下一执行者：**只追踪这篇报告的后续/同组 publication 是否明确绑定 gauge action、configuration sequence 或公开 archive；需逐条核对引用中的 producer 和数据来源，不从“Wilson fermions”推导 Wilson gauge action，也不把 500 与 220/221 或 80/100 合并。若没有明确 source ID/manifest 和获准 raw package，保留为 action-unresolved metadata lead 并结束该支搜索；F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`，C/F=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-02 C-lane ratio-of-means 与可分离配对不变性的回归实现

将前述 proposal 落为 [`c_lane_ratio_of_means_regression.py`](c_lane_ratio_of_means_regression.py) 和 [`c_lane_ratio_of_means_regression_20261202_v1/`](c_lane_ratio_of_means_regression_20261202_v1/)。corner 固定为 `(W25,W26,W35,W36)`，两个正 dyadic 样本行先逐角取均值，再作
`chi=-log(W36)-log(W25)+log(W35)+log(W26)`，精确比值为 `14/11`，`chi=0.24116205681688804`。错误的“逐行算 Creutz 再平均”给 `log(2)/2=0.34657359027997264`，与 primary 差 `-0.1054115334630846`；因此 fixture 能抓住先取 log 再平均的顺序回归。两个 bootstrap rows 分别用同一配置的两个长度-1 block，逐 draw 比值为 `2/1` 与 `1/1`；paired-index SHA-256 写入 JSON。对每角乘正可分离因子 `a_R b_T` 后两 draw 的 ratio 分别仍为 `2/1`、`1/1`；单独将 `W36` 乘 2 的负控使每 draw `Δchi=-log(2)`。

新回归 `3 passed`，合并 F 证书回归共 `8 passed`。C 诊断分母为 planned/valid/failed/abstained=`2/2/0/0`，只代表两个合成 paired rows。text flow：`two exact-dyadic rows -> same paired index rows -> four means -> ratio -> log -> mean-of-log negative control -> a_R b_T invariance -> single-corner negative control`。它验证 estimator wiring、corner order 和配对复用，不校准 MBB coverage、不检验真实 `0.02` 半宽门，也不改变 finite-T Creutz primary。生产 loop bytes、Markov/dependence receipt、coverage calibration 与独立分析误差收据仍缺，C 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 F-lane rational PSD dual exclusion checker

将一维 Hausdorff 外包 proposal 落为 [`f_lane_rational_dual_certificate.py`](f_lane_rational_dual_certificate.py) 和 [`f_lane_rational_dual_certificate_20261202_v1/`](f_lane_rational_dual_certificate_20261202_v1/)。reader 只接受整数或有理数字符串，逐项精确检查 `Z_B,Z_C` 对称 PSD；在 moment box 的全部八个顶点上构造
`<Z_B,B_min> + <Z_C,x A-B>`，对每个顶点精确最大化关于 `x` 的至多二次多项式，包括内部驻点。只有全盒严格最大上界 `<0` 才返回 `CERTIFIED_EXCLUSION`；`>=0` 时保留区域为 `UNRESOLVED_REGION_RETAINED`，错误/非 PSD/非对称/浮点 witness 则 `ABSTAIN`。

合成文本诊断记录四类输入：已知不相容盒最大值 `−3/10` 并可排除；正 ground-node 算例最大 pairing `26/375`，因此未被排除；驻点算例精确最大值 `1/4`；不定矩阵 negative control 被拒。诊断分母 planned/valid/failed/abstained=`4/3/0/1`（这里 valid 是可完成的有理算术场景，两个非负上界仍被留作未决）；测试 `5 passed`，与 C 测试合计 `8 passed`。文字流程：`C4..C7 rational box -> dual PSD -> 8 moment vertices + exact x extrema -> strict negative excludes / else unresolved -> malformed witness abstains`。

这只实现和验证了**证书读取器**；2026-12-03 增加的有限有理候选 proposer 见下节。此处仍没有真实 `C4..C7` 的共同区间、`q` 上界、coverage receipt、Nt16/Nt32 热污染或 F force error budget；不得把 synthetic `CERTIFIED_EXCLUSION` 解释成 production physics exclusion。任何候选证书不通过时保留整个节点区间并记录 `undecided` 与各类未访问分母。F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-02 C legacy snapshot adapter 同步 v4 resampling declaration

本轮 Wilson 全套首跑发现 `test_legacy_calibration_adapter_reads_one_snapshot_and_derives_current_schema` 失败：legacy adapter 从同一批 loop bytes 重算统计量，但写出的 nested `resampling_protocol` 仍停留在 v2 字段，current reader 已要求 exact-dyadic mean enclosure、ambiguous-mean fail-closed policy 和 planned-draw quantile-completion policy，因此 reader 按合同返回 `ABSTAIN_C_SUMMARY_RESAMPLING`。已将当前 reader 的三项 v4 policy 字段加入 adapter 生成的 summary；定向 `tests/test_wilson_c_lane_legacy_transaction.py` **7 passed**，随后 `python -m pytest -q tests/test_wilson_*.py --tb=short` 全套 **478 passed in 52.84 s**。这保持其 diagnostic-only、不可认证状态，并未改变 production bytes 或分母。


### 2026-12-02 Wilson 固定投影 pilot 与矩阵正谱交叉外包

- 【理论定义】C 保留 stout $(R,T)=(2,5)$、四角顺序 $(W_{25},W_{26},W_{35},W_{36})$、符号 $(-,+,+,-)$ 和四个总体均值的 signed log。C 的 canonical v4 算术包络、$L=\{2,5,10\}$ 配对 MBB、planned invalid draw 最坏补全及 $.02$ half-width 门照原合同执行。若另做 support/Taylor 交叉区间，pilot 可由协议在任何 loop bytes 读取前直接固定，例如四角 $p_i=1/4$。这是 $[-1/2,1]$ 支持的中点，可删除该交叉诊断对额外 pilot 样本的依赖，实际余项宽度由观测均值盒决定。四个均值、固定 $g\cdot W$ 与同一路径的 $U_2$ 用六事件及既有全路径 TV 账本；若想观察样本后挑选 pilot，只能使用另外的可审条件校准，或预先冻结有限 pilot 族并同时覆盖全部新增投影事件。该交叉区间仍需依赖证明，各图报告各自区间与预算。
- 【由现有合成证据支持】已有 [C 向外 ratio/Taylor 报告](c_lane_ratio_enclosure_20261201_v1/README.md) 在固定 pilot 和给定盒上核对余项极值与投影交集，并保留均值触及零的弃权。新增的无 pilot 样本默认值还没有用实际 C loops 检查宽度。
- 【需生产验证】C 需要明确获准的同路径四角 loops、配置/轨迹顺序、stout/SU(3)/axis/BC 与 arithmetic receipts、正均值、依赖或有限依赖证明、独立 MBB coverage 和 reviewer。图用同一 source hash 下的四角均值下界、三个 $L$ 的 bootstrap hull、invalid counts、预固定 pilot Taylor 交叉区间及 $.02$ 目标；near-zero 均值、打乱一个角点 ID、用观测均值事后选未覆盖的 $g$、漏掉失败 draw 是负控。文字行按 planned/valid/failed/abstained 报告。
- 【理论定义】F 主量为 $R_{\rm mid}=2.5$ 的 absolute stout $a_sa_tF=U_0(3)-U_0(2)$。若匹配 $N_t=16/32$ 的有限时分析能向外给出各 $R$ 纯前向真空扇区的完整矩阵 joint set，记 $M_j=C^{m=0}(R,4+j)$（$j=0,\ldots,3$），在 $T=4$ 吸收振幅及正的归一化。以候选 ground node $x=e^{-U_0}$ 和 Hermitian ground weight $G\succeq0$ 写 $N_j=M_j-x^jG$，构造 $6\times6$ block matrices
  $$
  A=\begin{pmatrix}N_0&N_1\\N_1&N_2\end{pmatrix},\qquad
  B=\begin{pmatrix}N_1&N_2\\N_2&N_3\end{pmatrix}.
  $$
  同一矩阵值正测度的其余节点 $y\in[0,x]$ 蕴含 $B\succeq0$、$xA-B\succeq0$，因二次型分别是 $(v_0+yv_1)^\dagger\,d\Sigma(y)\,(v_0+yv_1)$ 乘以 $y$ 或 $x-y$ 的积分。对已获覆盖的 bare kernel $k$，同时约束 $(M_1)_{kk}\le(1+q_{U,k}(5))xG_{kk}$。给定固定 $x$ 时，上述条件对 Hermitian $G$ 和 $M_j$ 为仿射 SDP 约束。为求区间可采用包含原 joint set 的矩阵外盒和向外的逐段 SDP dual 排除。单点不可行无法排除整段；非严格、不通过独立复算或预算未访问的盒均保留。分别外包 $x_2,x_3$ 并应用 $\log(x_2/x_3)$，用同源全局 joint set 可再收紧。
- 【理论定义】在合同的正 transfer trace 约定下，归一到同一固定 $N_t$ 的整块 thermal/mixed 余项 $K=C-M$ 也是 PSD。若同一时刻所有 bare kernel 的对角上界同时成立，$K_{ii}\le\tau_i$，则所有非对角项同步满足 $|K_{ij}|\le\sqrt{\tau_i\tau_j}$。例如已覆盖总污染比 $\Gamma_i=(h_i+x_i)_U$ 时，$K_{ii}\le[\Gamma_i/(1+\Gamma_i)]\,(C_{ii})_U$，因为 $q_i\ge0$。可据此向外包住 $M$ 的复矩阵项，无需为每个非对角热项再拟合独立区间。固定 $N_t$ 的共同正因子 $Z_0(N_t)^{-1}$ 可留在所有矩内而不改变节点；跨 $N_t$ 推导对角上界仍须满足既有归一化条件。
- 【假设】矩阵外包以同一 $R$ 的所有时刻使用同一固定 bare $\{\mathrm{identity},\mathrm{APE},\mathrm{stout}\}$ 基，真空扇区抽取后仍有共同正 transfer representation，允许 ground degeneracy 而仅要求 $G\succeq0$。用于基态时 $\log x$ 必须在审过的正节点域上计算。对所有矩阵元素和所有 $T=4,\ldots,7$ 均需有包含 thermal/mixed 真值的同步误差集合；四个 $T=5,6$ 对角分量既有收据不能给完整矩阵 $M_j$。逐时更新 GEVP basis 会改变矩序列；只有同一固定基的共同共轭保留上述约束。
- 【由现有合成证据支持】现有 F scalar rational dual checker 检验 strict-negative dual exclusion、正谱保留与不定 dual 弃权。新增 matrix-moment CPU pilot 已检查固定 x,G 下的 N0、A、B、xA-B 必要条件；它不求解 G、不遍历 x 盒，也不是充分条件或向外证书。详见 f_lane_matrix_moment_pilot_20261202_v1/README.md 与 tests/test_wilson_f_lane_matrix_moment_pilot.py。
- 【矩阵负控】取 M0=I, M1=I/2, M2=I/4+E, M3=I/8，E12=E21=1/10。各 Mj 最小本征值为 (1,0.5,0.15,0.125)，两个逐分量标量序列在 x=1/2、G=I 下通过且残差 B 最小本征值为 0；完整矩阵 ground-subtracted B 的最小本征值为 -0.1，未减 ground 时为 -0.08456。B_ground=x [I;xI] G [I,xI] 为 PSD，减去任意 PSD ground 项不会移除 raw B 的负 Rayleigh 方向。这说明逐时 PSD 与逐通道 scalar fit 不足以验证共同矩阵谱。
- 【需生产验证】F 的缺项仍包括 matched $N_t=16/32$ 原始矩阵及真实跨链协方差/独立性、共同端点及时间起点约定、完整 $q/h/x$/遗漏谱/模型覆盖、矩阵前向扇区的统计与数值区间、正 reference-force 及 estimator-matched 力预算。矩阵外包用于交叉核对，主预算仍按冻结的绝对 stout 四角及独立审阅执行。两 lane 维持 `NOT_READY/UNCERTIFIED`，F 为 `GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，封存数据关闭。

### 2026-12-02 C fixed-midpoint pilot 的合成精度代价

已将上述预先固定的 $p_i=1/4$ 路线接入 [`c_lane_projection_taylor.py`](c_lane_projection_taylor.py)，并新增 [`c_lane_fixed_midpoint_pilot_diagnostic.py`](c_lane_fixed_midpoint_pilot_diagnostic.py) 与 [`c_lane_fixed_midpoint_pilot_20261202_v1/`](c_lane_fixed_midpoint_pilot_20261202_v1/)。在固定同一组合成均值盒、signed-projection 半宽 `0.0015`、`U2=0.018` 下，固定中点产生的条件区间宽度为 `0.0347688`；旧的外部合成 pilot `(0.24,0.19,0.21,0.17)` 给出 `0.00516482`。图显示固定中点虽不消耗 pilot observations，但会把投影系数推至 `(-4,4,4,-4)`，在该例中区间宽度约为另一行的 `6.73` 倍，超过 `$0.02$` 精度门。旧 pilot 的窄区间只是方法差异图示，其来源与条件选择没有覆盖收据，不能当作有效基线、不能证明 fixed-pilot 较差的一般结论。

诊断文字流：`protocol 固定 p=(1/4)^4 -> 相同 synthetic loop-mean/projection/U2 输入 -> 六事件误差预算仍标 coverage_verified=false -> Taylor/log-box 交集 -> 记录区间宽度与 .02 门 -> 无真实 source/dependence/calibration receipt，C 维持 NOT_READY/UNCERTIFIED`。scenario denominator 为 `2/2/0/0`，但 physical-evidence denominator 仍为 `1/0/0/1`；无真实 loop bytes、MBB coverage 或封存输入。`python -m pytest -q tests/test_wilson_*.py --tb=short` 全套 **481 passed in 54.84 s**；这验证软件回归，不是 coverage 校准。

**下一执行者：**先用允许的 C-loop source bytes 计算同一四角 mean box，再按此协议默认值作 Taylor 交叉区间；将其与 frozen v4 paired-MBB primary interval、各自误差预算及 `.02` 门并列绘图。若固定默认值不够窄，不能从同一批 scored loops 事后挑 pilot；需另行预注册有限 pilot family 并同时覆盖每个投影事件，或使用确有独立性证明的 pilot split。无生产 source/coverage/reviewer receipts 时必须保留弃权，C lane 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 F-lane 矩阵正谱必要条件 CPU pilot

新增 [f_lane_matrix_moment_pilot.py](f_lane_matrix_moment_pilot.py)、[f_lane_matrix_moment_exact.py](f_lane_matrix_moment_exact.py)、[f_lane_matrix_moment_pilot_diagnostic.py](f_lane_matrix_moment_pilot_diagnostic.py) 与 [f_lane_matrix_moment_pilot_20261202_v1/](f_lane_matrix_moment_pilot_20261202_v1/)。输入为四个 Hermitian Mj、固定候选 ground node x in (0,1] 与 PSD 权重 G；先构造 Nj=Mj-x^j G，再用 dense float64/complex128 eigensolver 检查 N0、A、B、xA-B。任一最小本征值低于 -1e-10 就拒绝这个固定候选；全部通过只表示必要条件通过，不能证明 full matrix moment feasibility。算法没有 G proposer、x 网格或 outward-rounded eigenvalue/dual enclosure。

![Wilson F-lane synthetic matrix moment pencil checks](f_lane_matrix_moment_pilot_20261202_v1/matrix_moment_pencil.png)

图中左栏是两个满秩 synthetic excited spectra 与一个 matrix negative control 的必要矩约束最小本征值；中栏显示负控各 Mj 仍正定、两个 diagonal-only scalar residual B 为 0，但 joint residual B 为 -0.1；右栏 0.09403 仅由人为节点 0.78、0.71 算出，没有区间且不是物理力。完整 complex moment entries、summary、source/artifact hashes 和文字数据流见上述 report。synthetic scenario denominator=3/3/0/0，生产证据 denominator=1/0/0/1。聚焦回归 python -m pytest -q tests/test_wilson_f_lane_matrix_moment_pilot.py --tb=short 为 9 passed；覆盖 rank-deficient weak ground weight、共同 unitary congruence、逐通道可行但矩阵不定的负控、非 Hermitian/非 PSD 输入拒绝及报告 hash 完整性。

精确算术交叉检查已加入 f_lane_matrix_moment_exact.py：对 real-symmetric rational fixed candidate 枚举全部主子式并用 Fraction 精确计算；独立正谱样例通过，负控的 ground-subtracted B 在索引 [0,3] 给出精确主子式 -1/100，两个逐分量 scalar controls 仍精确通过。此项只排除固定候选的浮点误判，不支持 complex-valued measurement intervals，不搜索未知 x/G，也不产生整段外包证书。focused exact tests 为 7 passed。图和 README 已说明该范围，summary.json 含 exact witness 与 positive-fixture 的最小主子式。

下一位执行者的工作边界：

1. 先取得同一授权 calibration snapshot 的 R=2,3、Nt=16,32、固定 bare {identity, APE, stout} 基、t=4,...,7 完整 cross-correlator 矩阵，锁定 configuration/trajectory IDs、指标顺序、边界/归一化、时间起点与 bytes hashes；每个 T 都必须在同一固定 basis 中表达，逐时 GEVP 基变换不得拼成一组矩。
2. 对每个 R,Nt 从同一 paired configurations 建立所有矩阵元素的 joint interval/covariance 与 simultaneous coverage receipt；给出同源 full-block thermal/mixed PSD 上界和每个 bare kernel 的 kernel-indexed q_U，连同遗漏谱、浮点误差和独立 reviewer 收据。现有四个 T=5,6 对角 q/h/x bounds 不足以推出这些矩阵界。
3. 在以上外包到位后实现 SDP candidate proposer 加独立 outward checker：对整个正 x cell 和共同 G PSD 约束 residual pencils 与 q inequalities；仅当独立 checker 对整 cell 得到严格负 dual 上界才排除，否则记录 retained/undecided，含边界、早停与预算未访问 cell。固定 x,G 的 pilot pass 不能替代此步骤。
4. 分别得到 R=2,3 的共同覆盖 ground-node 外包后，传播 a_s a_t F=log(x2/x3)，报告 retained node cells、force interval、正 reference-force 下界及冻结的 absolute-stout 四角统计/系统误差预算；任何缺失都保留 full force region，不以点估计或对角拟合补齐。

下一诊断须附图：按 R 标出 retained/excluded x cells 与 dual margin；画出每个 cell 的最小 N0/A/B/xA-B 本征值、joint matrix outer-box 与 q-bound；最后并列 x2,x3 联合区域、log(x2/x3) 力区间和正 reference-force/error-budget gate。图注列明 source hashes、joint coverage denominator、planned/valid/failed/abstained 及人工/生产来源。现阶段没有真实矩阵 bytes、联合覆盖、污染界或力预算，故 F 仍 GROUND_STATE_FORCE_UNCERTIFIED，两 lane 为 NOT_READY/UNCERTIFIED，physical_score=null，sealed data 保持关闭。

### 2026-12-03 F-lane 有理 PSD dual 有限字典 proposer

新增 [`f_lane_rational_dual_proposer.py`](f_lane_rational_dual_proposer.py)、诊断脚本与测试，并生成 [`f_lane_rational_dual_proposer_20261203_v3/`](f_lane_rational_dual_proposer_20261203_v3/)。标量排除逻辑是：在给定 `q_U(5)` 下，合法正谱序列满足 `B_min⪰0` 与 `C=xA−B⪰0`；因此对任意精确有理 `Z_B,Z_C⪰0`，每个合法点的迹配对和非负。配对对 `(m1,m2,m3)` 仿射，对固定矩盒顶点关于 `x` 至多二次；reader 精确检查全部八个矩盒角、区间端点及凹二次的内部驻点。只有输入矩盒与 `x` 区间上的最大配对严格 `<0` 才排除该盒。此结论以输入矩盒、`q_U` 及二者对目标数据同时覆盖成立为条件。

Proposer 是**候选搜索器，不是 SDP solver**：枚举非零 primitive rank-one integer Gram 矩阵及 identity，并扫描 `Z_C/Z_B` 的有限 dyadic 相对尺度；零/零的恒等零配对已删除。有限字典不完备，没找到证书只表示 `UNRESOLVED_REGION_RETAINED`。报告列 `planned/valid/failed/abstained`；`abstained` 是未尝试候选总数，并细分为找到证书后的 `early_certificate_stop` 与候选上限导致的 `budget_stop`，两者不混记。图、精确分数、source/artifact hashes、文字诊断流和测试均在上述目录；`5 passed` 只检验软件合同。

![F-lane rational dual proposer synthetic outcomes](f_lane_rational_dual_proposer_20261203_v3/proposal_outcomes.png)

合成已知不相容盒得到精确 `−3/10` 并排除；正 ground-node 点的非零候选均未排除，最小上界为 `0/1`（边界零仍只能 retained）；cap=1 负控只检查一个候选，余下候选因预算截断而保留。预期分母 planned/valid/failed/abstained=`7905/2654/0/5251`，其中 `early_certificate_stop=2617`、`budget_stop=2634`；物理证据分母仍为 `1/0/0/1`。它们都是 synthetic rational boxes，没有 Wilson 数据或统计覆盖收据。

标量方法的诊断流：

```text
simultaneously covered rational moment box + q_U(5)
  -> finite nonzero PSD dictionary (Z_B,Z_C)
  -> exact Fraction reader checks all moment-box vertices and the entire x interval
  -> sup pairing < 0: exclude this complete box
  -> otherwise / dictionary miss / cap: retain all unresolved x values
  -> early-certificate-stop and budget-stop stay separate; no physical score
```

#### 2026-12-03 三算符矩阵 dual exact CPU 原型及后续

已经实现 [`f_lane_matrix_rational_dual.py`](f_lane_matrix_rational_dual.py)：固定实对称 `3×3` moment outer box、exact rational `6×6` dual；以所有主子式和 exact Bernstein 系数证明整段 q 矩阵 PSD，再以矩元系数符号和 `x` 两端精确求 `sup Φ`。其足够性逻辑如下：令 `M_j=C(T=4+j)`、`V(x)=col(I,xI)`、`B_M=[[M1,M2],[M2,M3]]`、`A_M=[[M0,M1],[M1,M2]]`。对 ground weight `G⪰0`，其余正谱要求 `B_M−xVGV†⪰0` 与 `C=xA_M−B_M⪰0`。逐 kernel `q_{U,k}(5)` 界给 `(M1)kk≤(1+q_{U,k})xGkk`。取 `λ_k≥0`、`D=diag(λ_k(1+q_{U,k}))`、`Z_B,Z_C⪰0`；若整段满足 `V†Z_BV−D⪰0`，则每个合法点必有
`Φ=⟨Z_B,B_M⟩+⟨Z_C,C⟩−Σ_k λ_k(M1)kk ≥0`。
因此只有在同时覆盖的矩阵外盒与整个正 `x` cell 上 `sup Φ<0` 才可排除整段。当前 Bernstein 检查以全部主子式多项式的 Bernstein 系数非负作为整段 PSD 的**充分条件**；系数有负值时并不宣称矩阵非 PSD，而是 retained。实对称 exact fixture 验证了 `Φ=-3/16` 的跨 kernel 排除、`Φ=-3/25` 的 q-multiplier 排除、含 `x=1/2` 的正谱保留、`Φ=0` 的严格负边界保留及 cap 截断保留。实现与图文报告见 [`f_lane_matrix_rational_dual_20261203_v1/`](f_lane_matrix_rational_dual_20261203_v1/)；测试 `6 passed`，scenario planned/valid/failed/abstained=`8/5/1/2`，`early_certificate_stop=1`、`budget_stop=1`，物理证据分母 `1/0/0/1`。这些是合成方法学验证，不含真实 loops 或覆盖收据。

![3x3 F-lane synthetic dual outcomes](f_lane_matrix_rational_dual_20261203_v1/matrix_dual_outcomes.png)

两项 exact rational fixtures：

1. 交叉通道负控：`M=(I,I/2,I/4+(E12+E21)/10,I/8)`，`x∈[49/100,51/100]`，取 `Z_B=0, λ=0, Z_C=zz†`、`z=col(e1,e2)`。直接得到 `Φ=(5/4)x−33/40`，全区间 `sup Φ=−3/16`，矩阵 dual 可排除该 cell；逐对角 scalar 条件仍允许 `x=1/2`。把 off-diagonal 置零后，同一个 dual 不应再通过严格负检查。
2. `q` 约束负控：`M=(I,I/2,I/4,I/8)`，`x∈[7/10,4/5]`，只对 kernel 1 设 `q_U=0, λ_1=49/100`，取 `Z_B=(0,e1)(0,e1)†, Z_C=0`。则 `V†Z_BV−D=(x²−49/100)E11⪰0`、`Φ=−3/25`，故整段排除；同一纯谱在含 `x=1/2` 的 cell 必须保留。

下一位执行者的可执行范围：先将有限字典从两个 pattern 扩为可配置的六维 integer Gram directions 与稀疏 `λ` dyadic/rational grid，记录“未访问/命中后早停/候选上限”三种分母；然后以 realification `H=A+iB ↦ [[A,−B],[B,A]]` 扩到 exact complex-Hermitian rational witness 和复数矩元的同步 Re/Im boxes。对 Bernstein 过度保守的 cell 可做有预算的 de Casteljau subdivision；任何未证明 PSD 的子 cell都 retained；q-matrix 半正定边界等号允许通过，dual pairing 上界等于零仍须 retained。图中列 `x` 子区间、min Bernstein coefficient、dual margin 与 budget stops。依旧不允许把 synthetic pass 当 coverage 或污染证明。回归需包括含 `x=1/2` 正谱保留、`Φ=0` 严格负门保留、非 Hermitian/非 PSD dual 弃权、矩元和 `q` 外盒端点扰动、`x` cell 外推失败与预算停止保留整段。矩阵 proposer 仍不能弥补 matched `N_t=16/32` raw matrices、联合统计覆盖、q/thermal/mixed 污染界及 force error budget；两 lane 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

#### 2026-12-03 六维 integer Gram proposer 扩展

按上段先完成实对称可封闭部分。`finite_matrix_dual_dictionary("expanded")` 保留 compact 兼容档，并增加一个确定性 1,276 项有限候选集：枚举六维向量 `z∈{-1,0,1}^6`、support `<=3`、首个非零分量固定为 `+1` 的 116 个 primitive directions；每个方向分别作为 rank-one `Z_C=zzᵀ`，以及作为 `Z_B=zzᵀ` 配 zero 或一个 kernel-indexed sparse `λ∈{1/4,49/100,4/5}`。候选身份去重；全程仍由既有 exact Fraction PSD/Bernstein checker 判定，不把 proposer 搜索结果当 SDP 完备性。

图与文本流程见 [`f_lane_matrix_rational_dual_20261203_v2/`](f_lane_matrix_rational_dual_20261203_v2/)；左栏列 dual pairing 的精确上界，右栏逐 scenario 堆叠 admissible / not-admissible / unvisited 数。已知 cross-channel 和 q-multiplier 两个不相容 toy 分别仍以 `−3/16`、`−3/25` 严格排除，分别检查 `1/1276` 和 `2/1276` 项即早停。包含 `x=1/2` 的正谱 cell 完整检查 `1276/1276` 项，`250` 项通过 q-PSD 充分检验、`1026` 项未能证明 q-PSD（候选不 admissible，不是运行时错误）；最优 admissible dual 上界变为 `1/80>0`，故整段仍 retained。cap=1 只检查一项，余下 `1275` 项标为预算未访问并保留整段。合并四个 scenario 的分母 `planned/valid/failed/abstained=5104/254/1026/3824`，`evaluated=1280`、`early_certificate_stop=2549`、`budget_stop=1275`；这里 `failed` 统计未能通过足够性 PSD 证明的候选，不是物理数据或测试失败。生产证据分母保持 `1/0/0/1`。

新增方向/稀疏乘子/去重/边界和输出哈希回归后，Wilson 定向模块 **9 passed**；`python -m pytest -q tests/test_wilson*.py --tb=short` **511 passed in 58.03 s**。v2 只更新该 exact proposer 的 synthetic panel，没有真实矩阵、joint coverage、污染 receipts、matched-`N_t` force 或授权；`physical_score=null` 不变。

**后续方法方向（已由下节推进为有限 CPU 原型，尚未接生产）**：exact complex-Hermitian realification对 $H=A+iB$（$A^T=A, B^T=-B$）使用
$$
\mathcal R(H)=\begin{pmatrix}A&-B\\B&A\end{pmatrix},\qquad H\succeq0\iff\mathcal R(H)\succeq0,
$$
把同步 Re/Im rational outer boxes 映射到 real-symmetric moment boxes；上下三角必须是共轭且对角虚部严格为零。复 trace pairing 与 realified pairing 相差因子 2，dual margin 输出需固定并注明该归一化；逐 kernel q 界在 realification 中对角复制，不能把同一 `q_U` 误计成两个独立物理通道。输入矩盒独立化若丢失 Re/Im 相关性只能扩大外盒、增加保守性，不得缩小覆盖集。测试先用 exact rank-one complex Gram fixtures 验证纯虚跨通道排除、正谱/零 margin 保留、global unitary congruence、共轭/对角约束、q-PSD 整 cell 证明和 budget-stop。再对 Bernstein PSD 过度保守的 cell 加预算受限 de Casteljau subdivision；每个未证子 cell 均 retained，所有子 cell 覆盖父区间且严禁把 `sup Φ=0` 判作排除。若 exact checker、Re/Im box 语义或归一化有任一歧义，先保留现有实对称能力并标出该输入 schema 限制；不得把复杂版本接生产 reader，除非 raw-matrix snapshot、同时覆盖与独立 source/operator review 齐备。

#### 2026-12-03 exact complex-Hermitian realification CPU prototype

已实现 `verify_complex_matrix_rational_dual`：每个矩元用 `{re, im}` 表示，允许各分量为精确有理数或闭区间，拒绝 float；强制对角虚部为零、上下三角精确共轭。用 `R(A+iB)=[[A,-B],[B,A]]` 将 3×3 Hermitian 矩盒外包到 6×6 real-symmetric box，并把 6×6 complex block dual 实数化后重排成 `[Re block0, Im block0, Re block1, Im block1]`。后一个 block permutation 是必要条件：没有它，Bernstein q-check 会把两个物理 block 与实/虚坐标错配。`q_U` 与 `lambda` 在 Re、Im 对角槽复制，但物理 kernel 数仍为 3；realified trace pairing 是 complex pairing 的 2 倍，接口 `max_phi_upper_exact` 返回除以 2 后的 complex 量，并另存未缩放实数化结果。

候选表目前只有三个唯一项：两条 compact real witnesses 加一条 `kernel 2` 的 exact phase-`i` cross-channel witness，不是 1276 维实候选表的完整复数旋转搜索。图文报告见 [README](f_lane_complex_matrix_rational_dual_20261203_v1/README.md) 与 [结果图](f_lane_complex_matrix_rational_dual_20261203_v1/complex_dual_outcomes.png)。七个 CPU 场景全部返回可解释状态：纯虚跨通道 `-3/16` 排除；`Im M2[0,1]∈[1/20,1/10]` 的 Re/Im 外盒以 `-7/80` 排除；q multiplier `-3/25` 排除；零 margin `0` 保留；包含 `x=1/2` 的正谱节点 `1/16` 保留；候选 cap=1 未访问的两个项保留；完整 compact proposer 在第二项找到证书并区分早停分母。图中左侧是 complex pairing margin 与零线，右侧分开 cap 未访问数与命中后早停数。测试 `9 passed`，含 exact trace 因子、global rational unitary congruence、非Hermitian/非PSD输入拒绝、q Bernstein 与 q 上界扰动、Re/Im 共轭区间、零 margin、正谱点和预算控制；这些都只是 synthetic rational method fixtures。物理证据分母仍 `1/0/0/1`。

已将 exact midpoint subdivision 落为 `verify_complex_matrix_rational_dual_subdivided`：只拆 Bernstein q-PSD 未证明的 cell；每个子 cell 必须独立通过 q-PSD 充分条件且 complex dual pairing 严格小于零才可排除，否则将完整闭区间列入 `retained_cells`。六个以上维度的 realified dual PSD 使用 exact rational Schur elimination，并在零 pivot 时检查整个剩余块为零。对合成 `q(x)=(x-1/2)^2 E11`，父区间 `[1/5,4/5]` 的最小 Bernstein 系数 `-9/100`、`Phi=-1`，父盒仍未决；二分为 `[1/5,1/2]` 与 `[1/2,4/5]` 后两个 child 的最小 Bernstein 系数均为 `0` 且 `Phi=-1`，所以两 child 可排除。`max_cells=1` 时两 child 均作为未访问项保留；`max_depth=0` 保留整个 parent；零 margin 仍保留。图文见 [README](f_lane_complex_matrix_subdivision_20261203_v1/README.md) 和 [分区/预算图](f_lane_complex_matrix_subdivision_20261203_v1/subdivision_cells.png)：左图列每段 `x`、最小 Bernstein 系数、`Phi` 与未访问状态，右图分别列 evaluated nodes 与终端 cells。该诊断 4/4 场景有明确输出，物理证据仍 `1/0/0/1`；定向测试 `4 passed`。

![Exact complex q-PSD midpoint subdivision and budget stops](f_lane_complex_matrix_subdivision_20261203_v1/subdivision_cells.png)

finite Gaussian-rational complex Gram dictionary 已有两档：support `<=2` 为 66 个六维 `{0,±1,±i}` 方向、726 项；support `<=3` 为 386 个方向、4246 项。首个非零元素固定为 `1`；每个方向生成一个 rank-one `Z_C`，以及 `Z_B` 配零或单核 `lambda∈{1/4,49/100,4/5}` 的十个组合，签名精确去重。图文见 [README](f_lane_complex_matrix_dual_dictionary_20261203_v2/README.md) 和 [搜索/分母图](f_lane_complex_matrix_dual_dictionary_20261203_v2/dictionary_search.png)：同一纯虚跨通道负控中 compact、support-2、support-3 都以 `Phi=-3/16` 找到证书，各在两次 exact checks 后早停；support-3 cap=1 时 4245 个未访问候选明确计入 budget-stop，父 `x` cell 保留。两档都是有限子集，不声称覆盖任意复数 PSD 证书。定向测试 `3 passed`，覆盖 726/4246 候选唯一性、纯虚 witness、早停/预算分母与 hashes。物理证据仍 `1/0/0/1`。

当前本地 CPU 方法边界已覆盖 midpoint subdivision、integer support-2/3 字典、Gaussian-rational support-2 网格、相关 Re/Im 轴外盒转换和一次 denominator-5 witness/subdivision 交叉夹具（见下节）。一般相关性只有在有来源的凸包含证明下才能给外盒；production source bounds 与 joint coverage 仍缺。所有未证明子 cell、`sup Phi=0` 与预算未访问 cell 仍 retained。复数版本尚未进入 production reader，也没有 matched `N_t=16/32` matrices、joint coverage、q/thermal/mixed contamination bounds、正 reference-force 或 force error budget；C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

#### 2026-12-03 分母二 Gaussian-rational support-2 dual 网格

在既有 finite dictionary 上新增 `expanded_rational_support2`：六个复维方向中，首个非零坐标归一为 `1`，另一个坐标的 Re、Im 分量取 `{-1,-1/2,0,1/2,1}`。由此得到 366 个 primitive directions；每个方向生成一个 rank-one `Z_C` 及十个 `Z_B` / sparse single-kernel lambda 组合，exact signature 去重后共 4026 项。它严格扩充既有 Gaussian-integer support-2 子网格，但仍只是复有理 PSD cone 的一个有限子集。

图文报告 [`f_lane_complex_matrix_dual_dictionary_20261203_v3/`](f_lane_complex_matrix_dual_dictionary_20261203_v3/) 保存协议、summary、source/artifact hashes 和候选分母图。对同一个 synthetic pure-imaginary cross-channel fixture，compact、integer support-2/3 与 rational support-2 均在 2 次 exact checks 后找到 `Phi=-3/16`；rational 搜索提前停止后 4024 项明确登记为 early-stop unvisited。cap=1 时检查 1 项、其余 4025 项登记为 budget-stop，dual 上界 `1/80`，整段 `x` 保持 `UNRESOLVED_REGION_RETAINED`。图左展示 exact margin 的浮点坐标视图和零线，图右按柱分显示 checked/unvisited 分母，并区分早停与预算停止。source/artifact hashes `8/8` 复核一致；扩展定向测试 `4 passed`，完整 `tests/test_wilson_*.py` 在算法改动后 `528 passed`。

文字流程：`六维 denominator-2 Gaussian-rational support-2 directions -> exact rank-one Gram + sparse lambda candidates -> complex-Hermitian/Re-Im parser -> q Bernstein + exact pairing -> strict negative excludes / otherwise retain full cell -> count early-stop and budget-stop separately`。此诊断不含真实 Wilson 矩阵、生产 q/热/混合污染界、matched `N_t=16/32` 静态力、统计覆盖或力误差预算；不改变 production reader 和物理分母。分母二字典定向回归当前 **5 passed**；完整 `tests/test_wilson_*.py` 为 **529 passed in 60.56 s**；source/artifact hashes `8/8` 复核一致。F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`，C/F 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

后续可将 rational dictionary 与 midpoint subdivision 做有限预算交叉诊断；每个被拆的 `x` 子区间都必须分别满足 q-PSD sufficient proof 和严格 `Phi<0`，漏掉、未访问或零 margin 的子段一律保留。相关 Re/Im joint set 的含入外盒 CPU 转换器见下节，但其来源包含性仍须外部建立。剩余 F gate 取决于真实矩阵和联合覆盖、q/thermal/mixed contamination、独立 source/operator review、正 reference-force 及匹配估计器误差预算；未取得这些证据前不晋级状态。

#### 2026-12-03 相关 Re/Im 不确定集的保守轴外盒

新增 `complex_entry_outer_box_from_vertices`，将调用者提供的 exact-rational complex vertices 转为 Re、Im 两个有理闭区间，供现有矩盒 parser 使用。辅助函数的前提写在 docstring/README：调用者必须先证明完整 joint uncertainty set 被给定 vertices 的凸包包含；它只算坐标极值，不认证凸包含、样本覆盖、来源或置信度。对相关线段端点 `(0,1/10)`、`(1/10,0)`，输出 `[0,1/10]×[0,1/10]`；5 个精确凸组合点都落在外盒内，而外盒多纳入 `(0,0)`，清楚显示丢弃 Re/Im 相关性只会放宽集合。float 顶点被 fail-closed 拒绝。对应定向回归包含在本轮 Wilson 全套 **529 passed** 中；当前 v3 报告 README 对该辅助方法及其不可认证的前提也有文字说明。

文字流程：`source must certify S ⊆ conv(vertices) -> exact rational vertex parsing -> coordinate minima/maxima -> rectangular outer box -> existing exact complex dual verifier -> possible loss of exclusion power only`。若来源只给相关散点、未证明 convex hull 覆盖全体 uncertainty set，则不得把转换结果当 sound coverage box；此时 abstain。该 helper 尚未替换 production reader，也未触及数据 hash/覆盖审阅；F 与 C/F 的认证状态、production 分母和封存边界均不变。

#### 2026-12-03 Gaussian-rational witness 与 midpoint subdivision 交叉夹具

将一般复有理 witness 直接送入现有 exact subdivision reader：唯一非零复向量分量为 block0/kernel0 的 `1` 和 block1/kernel0 的 `-2/5+4i/5`，`lambda_0=4/5`。其核 0 的 q 多项式为 `4/5 (x-1/2)^2`。在 parent `[1/5,4/5]` 上 q Bernstein 最小系数为 `-9/125`，虽 dual pairing 上界为 `-3/5` 也必须保留；exact midpoint children `[1/5,1/2]` 与 `[1/2,4/5]` 的最小系数分别为 `0`，且 pairing 均为 `-3/5`，于是完整 parent 可由两个 child 严格排除。`max_cells=1` 时只评估 parent，两个 children 都作为 `BUDGET_STOP_UNVISITED` retained，分母 evaluated/excluded/retained/budget-stop=`1/0/2/2`。这是一项精确构造的有限理性 witness fixture，不属于 denominator-2 图中计数的 4026 项字典。

文字诊断在 [`f_lane_complex_matrix_dual_dictionary_20261203_v3/README.md`](f_lane_complex_matrix_dual_dictionary_20261203_v3/README.md)；已有 [`f_lane_complex_matrix_subdivision_20261203_v1/subdivision_cells.png`](f_lane_complex_matrix_subdivision_20261203_v1/subdivision_cells.png) 图示 parent/children 的 Bernstein margin 与预算保留。dictionary report 场景分母为 `7/7/0/0`（六个有限字典/cap 案例加一个 rational subdivision cross-check）；完整 `tests/test_wilson_*.py` 回归 **529 passed in 60.56 s**，物理证据分母不变 `1/0/0/1`。方法结论仅是“精确 q-PSD 分段能挽救一个 parent sufficient-bound 失败”；不证明任意盒或矩阵都可通过有限 subdivision，也不提供生产的覆盖或 contamination bound。

#### 2026-12-03 正前向谱 q 的单调 force-envelope：条件推导与 shadow helper

在现有四角绝对力预算之外，新增独立条件 helper tasks/wilson_loop/force_budget.py 中的 propagate_absolute_force_budget_with_monotone_q、图文 runner tasks/wilson_loop/monotone_q_force_budget_diagnostic.py、回归 tests/test_wilson_force_budget.py 和报告 tasks/wilson_loop/monotone_q_force_budget_20261203_v1/。此 helper 不替换 lane contract 或 immutable reader，只有当 q 的正前向谱前提与 simultaneous q/h+x coverage 被独立证明后才可考虑接入。

令 C_R(T)=C_R^(0)(T)[1+q_R(T)+h_R(T)+x_R(T)]，记 S=h+x≥0、δ_R(T)=log[1+q_R(T)+S_R(T)]。T=5 的有效能量为 U_eff(R,5)=-log[C_R(6)/C_R(5)]=E_0(R)+δ_R(5)-δ_R(6)。在合同定义的正前向谱 q_R(T)=Σ_n a_n exp(-Δ_n T)、a_n≥0、Δ_n>0 下，q_R(6)≤q_R(5)，故 q 引起的单半径能量偏差 d_q,R=log[1+q_R(5)]-log[1+q_R(6)] 满足 0≤d_q,R≤log[1+q_R(5)]。对应 R=3 减 R=2 力偏差区间是 [-log(1+q_2(5)), +log(1+q_3(5))]，所以 q 力界可取 max(log1p(q_R2_T5), log1p(q_R3_T5))，无需把四个 q corner 的绝对值相加。

热与 mixed 项没有假设时间单调性。利用 δ_R(T)=log[1+q_R(T)]+η_R(T)，其中 η_R(T)=log[1+S_R(T)/(1+q_R(T))]∈[0,log(1+S_R(T))]，其力偏差区间可保守写为 [-log(1+S_3(6))-log(1+S_2(5)), +log(1+S_3(5))+log(1+S_2(6))]。实现按角点序 [R2_T5,R2_T6,R3_T5,R3_T6] 计算有符号区间；S=h+x 的界同时用于 h、x 各自分项门，systematic total 只计一次。helper 返回 CONDITIONAL_NOT_CERTIFIED_REQUIRES_SPECTRAL_RECEIPTS_AND_REVIEW，physical score 仍为空。

报告图有三栏：左栏展示 50 个假设 f_L 下 raw q cap，正谱单调界比原四角均匀 q cap 放宽 4 倍；相同预算下均匀 joint h+x cap 放宽 2 倍。中栏将同一组 synthetic 上界的旧四角 triangle 与新 signed-interval 分项并列。右栏画出正谱 q 单调前提、q 力区间和不作单调假设的 h+x 交叉端点流程。示例中旧 factorized q+h+x 四角上界为 0.3810528702，新 q+h+x 条件界为 0.1520473825，比值 0.399019。另以固定生成器抽查 4096 个正双态 q 和非负任意 h+x 角点，全部落入解析界内，最大绝对总偏差 0.0855429；这些是方法 stress draws，不是覆盖率或物理验证。反例 q(5)=0.02、q(6)=0.05 给 delta_q=-0.0289875，违反单调区间，scenario 计为 precondition abstention。方法场景分母 3/2/0/1，物理分母 1/0/0/1。

定向 force-budget 回归 35 passed；py_compile 与 git diff --check 通过；图文报告源 hash 5/5、artifact hash 6/6 复核一致。

后续执行要求：先让独立 reviewer 对 producer/exporter 的正谱、严格正 gap、端点因子化和 T=5/T=6 时间标签作源代码审阅；确认当前 q_U simultaneous interval 确实覆盖公式中的 q，并证明该有限-T effective-energy contamination 如何进入拟合 U0，或将差额完整纳入已覆盖的 model-truncation envelope。随后只在同一 immutable summary snapshot 上做 shadow reader，对比旧 four-corner bound 与新区间、保留旧结果，验证 alpha 账本、force positive-lower 与拟合/失败样本分母；任一假设或 receipt 缺失即回退原界或 ABSTAIN。此处不得把 helper 的 boolean/numeric pass、正谱 toy 或 cap 放宽倍数当成物理 gate。C finite-T Creutz 和 F ground-state force 仍 NOT_READY/UNCERTIFIED；F=GROUND_STATE_FORCE_UNCERTIFIED，physical_score=null，sealed inputs closed。

![正前向 q 单调界、force bound 对照和适用前提](monotone_q_force_budget_20261203_v1/monotone_q_force_envelope.png)

#### 2026-12-03 正前向 q 与 h+x 的联合 log 区间：cross term 消去

在 `force_budget.py` 增加 shadow helper `propagate_absolute_force_budget_with_joint_monotone_q_log`、runner `joint_monotone_q_force_budget_diagnostic.py`、回归以及报告 `joint_monotone_q_force_budget_20261203_v1/`。它与上一节 monotone-q helper 并列，不接 immutable reader 或 lane contract；q、h+x 分量门仍分别核验，只把 total systematic 的 factorized `q_bound + hx_bound` 换成联合 force interval。

对固定 `R` 记 `u=q_R(5)`, `v=q_R(6)`, `s_T=(h+x)_R(T)`。在 `0<=v<=u<=Q_5`、`0<=s_T<=S_T` 下，
`D_R=log[(1+u+s_5)/(1+v+s_6)] ∈ [-log1p(S_6), log1p(Q_5+S_5)]`：下端由 `(1+u)/(1+v+S_6) >= 1/(1+S_6)`，上端将分母下界取 1。把 `R=3` 区间减去 `R=2` 区间即得 force interval。相较分别加 `log1p(Q_5)` 与 `log1p(S_5)`，`log1p(Q_5+S_5)` 自动去掉 `Q_5*S_5` 交叉项；没有假设 `s_6<=s_5`。

合成 cap `q=[.70,.65,.85,.80]`、`S=[.50,.30,.45,.20]` 按 `[R2/T5,R2/T6,R3/T5,R3/T6]` 排序时，旧 factorized `q+hx` 力界为 `1.2491135`，新 joint interval 为 `[-.9707789,1.0952734]`，绝对上界 `1.0952734`。4096 个从正双态前向谱生成的 `q(T)` 样本均同时满足已声明 q caps，并落入 joint interval；最大实测偏差 `.5239993`。非单调负控 `q_3(5)=.10, q_3(6)=.15` 得偏差 `-.0444518`，被区间正确排除。图和详细 denominator/source hashes 在报告；这只是代数与 synthetic stress，不是物理覆盖。

![Wilson q+h+x 联合 log 区间、合成 stress 与负控](joint_monotone_q_force_budget_20261203_v1/joint_log_bound.png)

文字流：`simultaneous Q5/S5/S6 -> 正谱 q(6)<=q(5) -> 各 R joint log interval -> crossed R-force interval -> 原分项 gate + joint total gate -> 缺覆盖/谱 receipt 则 ABSTAIN`。方法分母 `4096/4096/0/0`，物理 measurement `1/0/0/1`。

**下一执行者：**独立审阅 exporter 的正谱、正 gap、相同 estimator 和 T=5/6 标签；由 simultaneous q/S receipt 证实四角输入同时覆盖并核对同一 alpha ledger。仅在 immutable snapshot 上 shadow 对比旧、新界限与统计/拟合 U0 桥；对 `q` 单调违例、`S` 界未覆盖、正 reference-force 下界缺失或预算超限均保留旧界/弃权。该区间本身只界有限-T contamination，不能替代 fit-U0 transfer、ground-state spectral/thermal/mixed 污染界或误差覆盖。Wilson 两 lane 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

#### 2026-12-03 C-lane 在均值盒与投影 slab 上的 exact Creutz 极值

新增 shadow reducer `c_lane_exact_box_projection.py`、诊断 `c_lane_exact_box_projection_diagnostic.py`、回归和图文报告 `c_lane_exact_box_projection_20261203_v1/`。它不接 C production reader，不替换 frozen v4 paired-MBB primary interval；输入仍是四角均值盒、已构造好的同路径线性投影区间与固定 `g`。

直接在可行集 `L_i<=mu_i<=U_i`, `a<=g·mu<=b`, `mu_i>0` 上优化 `chi(mu)=Σ_i s_i log(mu_i)`, `s=(-,+,+,-)`。四个导数 `s_i/mu_i` 均非零；若 extremum 不在投影 slab 边界，所有自由坐标都必须落在 box 边界，故 extremum 是可行 box vertex。若 slab 边界激活，KKT 条件 `s_i/mu_i=lambda*g_i` 给每个 free coordinate `mu_i=(s_i/g_i) z`。枚举每个坐标的 lower/upper/free 共 `3^4` 个 active faces 和 slab 两端；当 `Σ_free s_i != 0` 时 `z` 由有理数约束唯一决定，当其为零时需检查平衡 remainder 并沿可行 `z` ray 取目标常值。当前实现对存储的 binary64 输入按精确 dyadic `Fraction` 判可行性，对候选 `log(mu_i)` 用 interval arithmetic 向外包络。

固定中点 pilot `p=(.25)^4`、`g=(-4,4,4,-4)`、四个合成均值盒 `[[.24,.29],[.18,.25],[.20,.27],[.17,.23]]` 及投影区间 `[-.075,-.045]` 下，原 Taylor+log-box 交集为 `[-.1432660,.0322425]`，宽 `.1755085`；exact box-projection shadow interval 为 `[-.1218898,.0209582]`，宽 `.1428480`，约为旧宽度的 `81.39%`。`9^4=6,561` 点的离散网格中 441 点满足 slab，全部落入 exact 区间；该网格只是实现 cross-check，global-extremum claim 依赖上面的 active-face/KKT 枚举。empty slab 和 `mu` 下界触零分别 `ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION`、`ABSTAIN_NONPOSITIVE_MEAN_LCB`。

![C lane exact box-projection 与 Taylor 区间对照](c_lane_exact_box_projection_20261203_v1/exact_projection_vs_taylor.png)

文字流：`同路径四均值盒 + 同路径 g·mu interval -> 可行盒/投影 slab -> box vertices + 两 slab 面全 active-face KKT -> Fraction feasibility + outward logs -> 与旧 Taylor 交集对照 -> 统计/来源覆盖仍由外部 receipt 决定`。synthetic extremum `1/1/0/0`，物理 measurement `1/0/0/1`；六事件 alpha ledger 沿用现有候选 helper 的条件账本，`coverage_verified=false`。

**独立极值器交叉检查已推进，剩余验证见下节。**该方法尚未接 immutable C reader；不得从 scored loops 挑 `g`，不得复用占位 hash 或把离散网格检查当证明。真实四角 source、同路径事件覆盖、Markov/gap/TV、invalid-draw coverage 与 reviewer receipt 仍未齐；C 保持有限-T Creutz estimand，Wilson C/F 继续 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

#### 2026-12-03 C-lane active-face/KKT 极值器的独立 interval B&B 交叉检查

新增独立模块 [`c_lane_interval_branch_bound.py`](c_lane_interval_branch_bound.py)、runner [`c_lane_interval_branch_bound_diagnostic.py`](c_lane_interval_branch_bound_diagnostic.py)、回归 [`../../tests/test_wilson_c_lane_interval_branch_bound.py`](../../tests/test_wilson_c_lane_interval_branch_bound.py) 与报告 [`c_lane_interval_branch_bound_20261203_v1/`](c_lane_interval_branch_bound_20261203_v1/)。新算法不枚举 active faces，也不解 KKT：对存储的 binary64 均值盒和 `g·mu` slab 先按 exact dyadic `Fraction` 计算线性投影区间，用单约束 interval-consistency 逐坐标缩盒；只有精确投影范围与 slab 不相交时才剪枝。正对数目标在每个盒上用单调端点加 `mpmath.iv` 形成外包；全局最小值由最低叶下界与已验证可行 witness 上界夹住，全局最大值反向处理。每次 subdivision 的 parent、精确 midpoint、两个 raw child、child 约化盒/剪枝状态，以及全部可行 leaf 与 witness 都在压缩 `exact_cell_ledger.jsonl.gz` 中保留。

主 pilot 的 active-face 极值为 `[-0.1218898176, 0.0209581585]`。独立 B&B 在 `3,948` 次二分后得到最小值 bracket `[-0.1455871991,-0.1156163139]`、最大值 bracket `[0.0140627818,0.0439258811]`，每端 bracket 宽度均不超过 `0.03`；两个 KKT 端点都落在对应 bracket 内。`3,949` 个 feasible leaves 写入完整 ledger。退化 slab `[0,0]` 的 `Σ_free s_i=0` fixture 在 256 次预算后保留 257 个叶并显式 `ABSTAIN_SUBDIVISION_BUDGET`，其宽外界仍包住 active-face 区间；零 subdivision 预算 pilot 也保留根盒。singleton projection corner 零分裂即闭合；empty slab 在第一步弃权。图把 KKT 区间与独立外界并列，并按场景给出分裂/保留计数：方法场景分母 `5/2/0/3`，物理 measurement `1/0/0/1`。定向回归 **4 passed**，包含可行 witness、有理 slab、active-face 端点包含、全叶记录、退化与 singleton/empty 控制；source/artifact hashes 和压缩 ledger hash 在报告复核。

![Wilson C-lane active-face extrema 与独立 interval B&B 外界](c_lane_interval_branch_bound_20261203_v1/independent_extrema_enclosures.png)

**后续：**再加入小批量有固定 seed 的低维随机盒，对照所有可行 active-face case 与 B&B bracket，特别把单 free coordinate、`Σ_free s_i=0` 的 ray、slab 与 box face 相切、可行集只含边界点作为单独分母；用更紧的 slab-aware log bound 评估能否降低当前 `3,948` 次分裂开销。若任一随机 KKT endpoint 落在已收敛 bracket 外，应先停用 active-face reducer 并最小化反例。之后才考虑在同一 immutable C snapshot 上 shadow 对比 frozen MBB primary、Taylor interval、exact KKT 与 B&B，沿用 `.02` half-width 门。当前交叉检查仅一组非退化主盒加精确退化/边界夹具，不等于随机空间全局证明，也不建立统计覆盖；缺 source、coverage、Markov/gap/TV 和 reviewer receipt 时继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


#### 2026-12-03 C-lane interval B&B 固定种子 active-face 交叉压力诊断

将上一节的“单 free coordinate、退化 ray、slab/box 面相切、随机可行盒”边界落为图文版本 [`c_lane_interval_branch_bound_20261203_v2/`](c_lane_interval_branch_bound_20261203_v2/)，扩展 [`c_lane_interval_branch_bound_diagnostic.py`](c_lane_interval_branch_bound_diagnostic.py) 与 `tests/test_wilson_c_lane_interval_branch_bound.py`。在既有主 pilot、平衡退化 slab、投影极值 corner、零 subdivision 和空 slab 外，加入一个三坐标固定/单坐标可动的活动 slab，以及 `numpy.default_rng(seed=20261203)` 生成的六个窄随机正均值盒。对活动面枚举器返回的每一个可行 extremizer candidate，都检查其 outward objective interval 被独立 B&B 的全局外区间包含；同时保留全局 min/max endpoint bracket 交叉检查。

诊断共 12 个方法场景：8 个达到设定外区间精度，4 个显式 abstain，无算法失败。检查了 213 个 active-face candidates；所有非空可行场景的候选值区间均落入 B&B 全局外包。单 free-coordinate 例用 5 次 split 闭合；六个随机盒中五个闭合，seeded_random_box_03 在 600 次预算后保留 601 个可行叶并弃权。balanced `Σ_free s_i=0` ray 在 256 次预算后仍保留；singleton projection corner 零分裂闭合，明确覆盖 slab 与 box face 相切且可行集退化到边界点的情况。原主 pilot 仍需 3,948 次 split 才达每端 0.03 宽度，显示 natural signed-log cell bound 的效率瓶颈没有被这轮解决。

图左并列 active-face/KKT global endpoints 与独立 interval B&B 外界；图右列出每个情景 split 和 retained-leaf 数，区分通过与预算弃权。compressed exact ledger 记录所有父子盒、投影范围、外界和可行 witness。定向测试 **4 passed**，覆盖主 extrema、所有 cell ledger、预算弃权、单 free-coordinate、随机候选 containment、边界 corner/empty slab 以及 source/artifact hashes。该固定 seed 压力测试仅检查这些具体盒中的实现相容性；不等于连续随机空间的全局证明、统计覆盖或物理来源验证。

![C-lane random-box active-face 候选与 B&B 外界、细分预算](c_lane_interval_branch_bound_20261203_v2/independent_extrema_enclosures.png)

**slab-aware signed-log bound 已完成 CPU 方法边界；下一项转为 source-bound shadow review。**新界的逐项证明和量化对照见下节；固定 seed 和精确网格只验证实现，不代替 source coverage、`g` 独立构造、Markov/gap/TV 或 reviewer receipt。后续若使用已开放 D development snapshot，只能标为 retrospective development shadow；不得称 calibration/confirmation，也不得读取 sealed IDs。C lane 仍需真实 C-loop source/coverage 与独立 receipt，有限-T Creutz estimand 不变；C/F 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

#### 2026-12-03 C-lane slab-aware affine signed-log envelope

新增 [`c_lane_affine_log_bound_diagnostic.py`](c_lane_affine_log_bound_diagnostic.py)、定向测试 [`../../tests/test_wilson_c_lane_affine_log_bound.py`](../../tests/test_wilson_c_lane_affine_log_bound.py) 和[图文报告](c_lane_affine_log_bound_20261203_v1/README.md)。对正区间 $x\in[l,u]$，`log(x)` 的 secant chord 是全区间下界，任一切线是上界；`-log(x)` 的切线是下界、负 secant 是上界。因此对

```text
chi(mu) = -log(mu0) + log(mu1) + log(mu2) - log(mu3)
```

每个四维均值 cell 都可形成下/上两个 affine enclosure。Affine slope 的 secant 对数使用 `mpmath.iv` 外包，再取 dyadic rational center；其最大系数舍入误差乘各坐标正上界后加到余项。中心 affine objective 在精确 `Fraction` box 与闭 slab 交集上作 LP：枚举 box 顶点，以及每个 slab 面上至多一个未固定坐标的所有精确有理顶点。最终将该界与原 monotone natural interval 求交；没有可行枚举顶点或两个外包不相交时 fail closed。

同一 pilot、同一 `0.03` 每端宽度门下，natural interval B&B 需 `3,948` 次 split；affine intersection 需 `33` 次，约减少 `119.6×`。Minimum bracket 从 `[-0.1455872,-0.1156163]` 收紧为 `[-0.1223604,-0.0938591]`；maximum bracket 从 `[0.0140628,0.0439259]` 收紧为 `[-0.0086135,0.0212449]`。active-face/KKT extrema `[-0.1218898,0.0209582]` 的两端仍落在新 bracket 内。

同一批 12 个场景对比：natural `8/12` 有效、4 弃权；affine `10/12` 有效、2 弃权；两者失败均为 0。新增界将 balanced degenerate ray 从 256 次预算弃权改为 107 次 split 闭合，将 `seeded_random_box_03` 从 600 次预算弃权改为 4 次闭合；zero-budget 和 empty-slab 仍正确弃权。213 个 active-face candidates 的每个 objective interval 均被两种 B&B 外界包含。Pilot 上 $7^4=2,401$ 个 exact rational 网格点中 175 个满足 slab，175/175 均在 affine root 外界内，0 个逃逸；网格是 sanity check，soundness 来自 affine/tangent/secant 和 LP 余项推导。定向回归 **3 passed**，覆盖根 cell 收紧、KKT containment、split 数下降和 exact rational grid 点。

![Natural 与 slab-aware affine 界的全局区间和分裂次数对照](c_lane_affine_log_bound_20261203_v1/natural_vs_affine_intervals.png)

文字流：`正均值盒 + 冻结投影 slab -> signed-log tangent/secant affine envelopes -> exact rational slab-LP extrema -> secant coefficient outward error -> 与 natural interval 求交 -> 独立 active-face/KKT 与 rational-grid 对照 -> 保留全部预算叶`。源/图/artifact hashes `4/4`、`4/4` 通过。该界只解决 deterministic box/slab extrema 的效率，不是 paired-MBB 覆盖、物理数据来源、finite-T 误差、或 `g` 预注册性的证明。后续可在同一开放 development snapshot 做 retrospective shadow，对照 frozen MBB primary、Taylor、active-face 和两种 B&B；只作开发诊断，不进入 confirmation。物理 gate 继续 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

#### 2026-12-03 C-lane 已开放 D0–99 snapshot 的六事件 Taylor / active-face / 双 B&B 回溯影子

在 [`c_lane_development_shadow.py`](c_lane_development_shadow.py) 中实现并运行了前述 source-bound method shadow，报告与图在 [`c_lane_development_shadow_20261203_v1/README.md`](c_lane_development_shadow_20261203_v1/README.md) 和 [`method_intervals.png`](c_lane_development_shadow_20261203_v1/method_intervals.png)。输入端只捕获并验证既有 `development.npz`、`development_provenance.json`、`development.commit.json` 三个文件；IDs 为 0–99，loop-array SHA-256 `513b67…d243dcc`，source transaction denominator `3/3/0/0`。primary 区间读取既有归档 summary，并核对其 manifest 中的 summary digest、四个输入 hash，再与重新计算的点值/端点比较（差异容差 `2e-12`）。未读取 validation、gap、holdout、confirmation、raw gauge 或 GPU 文件，也未将 raw transaction bytes 复制入结果包。

对每个既定 `L=2,5,10`，保留原 frozen MBB primary 的 10,000 个 same-index circular draws，并以同一批 indices 构造六个经验 percentile 事件：四个正 loop means、固定 midpoint `p=(1/4)^4` 的 signed projection mean、以及同源 `U2` 上界。名义分配按 `alpha_C/6=0.0041667`，双侧事件每尾 `alpha_C/12=0.0020833`，`U2` 单侧尾 `alpha_C/6`。这些是**描述性的 MBB 分位数**，不是经过 Markov/gap/TV 或 bootstrap coverage 验证的六个置信事件；报告单独记为 retrospective development，不能进入 calibration/confirmation。

| L | frozen MBB primary | six-event Taylor intersection | active-face extrema | natural B&B / splits | affine B&B / splits |
|---:|---:|---:|---:|---:|---:|
| 2 | `[0.095313, 0.113508]` | `[0.055290, 0.153959]` | `[0.081000, 0.128228]` | `[0.057967, 0.144727]` / 15 | `[0.080717, 0.128253]` / 3 |
| 5 | `[0.095885, 0.113422]` | `[0.052291, 0.156521]` | `[0.080344, 0.128871]` | `[0.058079, 0.145937]` / 18 | `[0.080046, 0.128903]` / 3 |
| 10 | `[0.097846, 0.111785]` | `[0.052281, 0.157555]` | `[0.080826, 0.129440]` | `[0.057793, 0.145924]` / 19 | `[0.080538, 0.129473]` / 3 |

六事件 Taylor 每端 half-width 为 `0.0493–0.0526`，在这些经验输入上没有优于 frozen MBB 的数值宽度；但不能据此说 MBB 覆盖优于 Taylor，因为两边都没有独立覆盖证明。给定经验 box/slab 后，active-face 每个 L 检查 `30/28/28` 个候选；natural 与 affine B&B 两边对全部候选都 containment=`true`（各 `3/3`），affine 只需 3 次 split，natural 需 15–19 次。B&B 停止门是每个极值 bracket `0.03`，不是 MBB 的 `.02` half-width 精度门。图中上板并列五种区间，下板显示 half-width；虚线只标原主方法数值目标，不代表 coverage。

本轮测试：C development shadow、Taylor、active-face、natural/affine B&B 五组定向集 **36 passed**；PR #6 全仓 CPU suite **1,095 passed in 214.19 s**；`py_compile` 通过；报告 manifest `17/17` SHA-256 一致。新增测试覆盖 alpha 分配、角点顺序、same-index 投影/U2 运算、错误索引形状/类型、SU(3) 支持/非有限输入 fail-closed，以及归档 primary summary 与输入 hash 的绑定。代码接口中 TV 输入设为 `0` 仅用于演示 alpha 算术；报告明确没有 independent TV bound receipt，不能解释为已证 TV=0。

**结论与下一步：**本轮完成了方法传播与 deterministic enclosure 的 same-source 交叉核验，没有缩小任何统计/物理证据缺口。继续前不得复用 D0–99 声称 calibration 或 confirmation，也不应通过改 pilot、alpha、block length 或删掉 invalid draws挑选更窄区间。后续若有独立且获授权的 C calibration transaction，先对该新 split 复核路径 ID 与 trace/kernel 来源，分别提交可验证的 six-event coverage、`gamma_ps`/initial-TV 或有限依赖界、U2 support/source 证据与 independent review；再按冻结 `.02` 门做 blind confirmation。若独立输入尚未出现，只能扩展不使用 sealed data 的 synthetic stress/区间舍入负控并附失败分母。当前 C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed；本 TODO 保留。

#### 2026-12-03 C-lane active-face / affine B&B 多 seed、跨尺度压力诊断

依据上节“无新增独立数据时只扩展 synthetic stress”的边界，新建 [`c_lane_interval_multiseed_stress_diagnostic.py`](c_lane_interval_multiseed_stress_diagnostic.py)、测试 [`../../tests/test_wilson_c_lane_interval_multiseed_stress.py`](../../tests/test_wilson_c_lane_interval_multiseed_stress.py) 和[图文报告](c_lane_interval_multiseed_stress_20261203_v1/README.md)。本轮固定三组 seed `20261201/20261202/20261203`，每组生成 24 个正均值盒（共 72）；下界按 log scale 覆盖 `[1e-4,0.9]`，相对宽度覆盖约 `1e-5–0.63`，投影 slab 宽度相对各盒的总 signed span 跨约 `1e-5–0.50`。端点用 `nextafter` 向外扩；每个随机可行盒都显式构造 interior witness。另加 exact projection corner、balanced degenerate ray、single-free-coordinate、empty-slab 和 zero-subdivision-budget 五个控制。

每个场景用 exact-dyadic active-face/KKT 枚举和独立 affine-intersection B&B 交叉检查；B&B tolerance `.03`、80 dps、一般场景最多 300 次 subdivision。77 个场景分母 `planned/valid/failed/abstained=77/76/0/1`；76 个有全局外区间的场景中 KKT objective interval 全落入 B&B enclosure，0 个 endpoint escape。B&B 状态分母 `75 CONDITIONAL_INTERVAL_BNB_EXTREMA / 1 ABSTAIN_SUBDIVISION_BUDGET / 1 ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION`；零预算控制仍返回并保留宽外界，balanced ray 达到精度，累计 446 次 split、单例最多 60。外区间宽度中位数约 `.03985`、第 90 百分位 `.29552`，反映盒/投影宽度差异；图上 active-face 与 B&B 区间宽度在大部分场景重叠，预算弃权单独标红。

![三 seed 跨尺度 C-lane active-face 与 affine B&B 压力比较](c_lane_interval_multiseed_stress_20261203_v1/active_face_vs_affine_bnb_stress.png)

文字流：`3 fixed seeds -> positive logscale boxes + nextafter slabs -> exact dyadic KKT extrema -> affine B&B outer interval -> endpoint containment / budget / empty-slab denominators -> physical gate unchanged`。定向新测试 **2 passed**，`python -m pytest -q tests/test_wilson*.py --tb=short` **558 passed in 73.26 s**；source/artifact SHA-256 均通过。此为有限种子方法压力证据，不能替代连续输入空间证明、统计覆盖、生产 source identity 或 q/thermal/mixed contamination receipt；无生产或 sealed 数据被读取。生产证据仍 `1/0/0/1`、C/F `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**下一位执行者（此版本后续由 v5 更新）：**扩大 near-zero、subnormal、slab tangency 和 sign-preserving coefficient stress，并用独立高精度点计算抽查每个 exact KKT 候选。以下 v5 记录已完成这些 CPU 方法边界，但仍不能把有限压力样本解释成普遍可靠性或 calibration；真实推进还需 C 授权 ordered chain/source/coverage 与 reviewer receipts，F lane 需 matched `N_t=16/32` matrices 与独立谱/热污染界。

#### 2026-12-03 C-lane 极值交叉检查的 subnormal 溢出修复与 exact-candidate Decimal 审计

在 v3 增加三 seed sign-preserving 投影系数扰动、exact tangent slab、near-zero positive LCB 后，又加 binary64 最小正 subnormal `5e-324` 控制，发现旧 affine B&B 在形成 `1/x` 切线斜率后将 mpmath 有限大数转为 binary64，导致 `Fraction.from_float(inf)` 异常。修复 [`c_lane_interval_branch_bound.py`](c_lane_interval_branch_bound.py)：直接读取 mpmath directed interval 的 dyadic endpoint 并精确构造 `Fraction`，避免中间 float 溢出；非有限 endpoint 显式报 arithmetic error，不静默扩大或丢失区间。

为审计 subnormal KKT 点，active-face 输出 [`c_lane_exact_box_projection.py`](c_lane_exact_box_projection.py) 为每个候选新增精确有理数坐标 `mu_fraction=[[numerator,denominator],...]`，保留已有 float 字段供绘图/兼容使用。诊断 runner 独立以 120-digit `Decimal.ln` 从分子/分母重建所有 candidate point；这仍是点值交叉检查而非 outward interval proof。固定三 seed 的 72 个 log-scale 正均值盒、24 个 sign-preserving coefficient-perturbation 盒，以及八个 exact boundary / tangent / degenerate / single-free / `1e-300` / `5e-324` / infeasible / zero-budget controls，共 **104** 个方法场景：`planned/valid/failed/abstained=104/103/0/1`。B&B 状态为 `102 CONDITIONAL_INTERVAL_BNB_EXTREMA / 1 ABSTAIN_SUBDIVISION_BUDGET / 1 ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION`，累计 623 次细分，最多 60 次/场景。

120 位 Decimal 检查了全部 **1,681/1,681** 个 exact-rational active-face candidates，0 个候选 interval escape（绝对点值核验阈值 `1e-12`）；**103/103** 个构造 witness 按精确 dyadic box/slab 检查可行，且其 Decimal 目标落入 B&B 外区间。`5e-324` 控制的 active-face 区间 `[-0.1823215568, 0.7137664678]` 被 20 次 subdivision 后的 affine B&B 外区间 `[-0.1824961439, 0.7137664678]` 包含。exact tangent `[1,1]`、near-zero 和 perturb 控制也通过；空 slab 正确 abstain，zero-budget case 保留宽外界且标记 budget。可视化与文字流程见 [`c_lane_interval_multiseed_stress_20261203_v5/README.md`](c_lane_interval_multiseed_stress_20261203_v5/README.md) 和 [`active_face_vs_affine_bnb_stress.png`](c_lane_interval_multiseed_stress_20261203_v5/active_face_vs_affine_bnb_stress.png)。报告 source/artifact hashes 均匹配。

定向 exact-projection / B&B / stress / mpmath-compatibility 测试 **11 passed**；最新 Wilson 全套 `python -m pytest -q tests/test_wilson_*.py --tb=short` **559 passed in 73.34 s**；全仓 `python -m pytest -q tests --tb=short` **1,117 passed in 204.05 s**。`py_compile`、`git diff --check` 和报告 source/artifact SHA-256 均通过。v1–v4 目录保留作历史快照；v5 才对应 exact rational candidate audit 与修复后 source hash。

文字诊断流：`exact input box/slab -> Fraction active-face KKT candidates + serialized exact coordinates -> 80-dps affine interval B&B -> 120-digit Decimal point-value cross-check -> exact dyadic witness feasibility -> pass/failed/abstained and B&B-budget denominators -> image + text flow -> physical gate unchanged`。

**下一位执行者：**当前 `requirements.txt` 固定 `mpmath==1.4.1`，新 compatibility test 已核对 `_mpi_` 对 `1e323` 倒数的有限 dyadic outward enclosure，并拒绝 infinity；若升级 mpmath，必须重跑这些端点转换与 subnormal 测试并核对内部 endpoint tuple 语义。随后仍只做 source-bound production shadow：获取 C 的授权 ordered chain、loop bytes/kernel/geometry/normalization hash、独立 Markov-gap/TV 或有限依赖证明、six-event coverage 和 reviewer receipt；F 获取同空间体积/同 action 的 matched `N_t=16/32` 全 `3×3` matrices、独立谱/热/混合污染界、正 reference-force simultaneous lower bound 与冻结误差预算。没有这些原始证据时 C/F 保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed；不以 synthetic pass 替代物理门。

### 2026-12-03 Wilson：有限-T Creutz 到基态静态力的条件 log-residual 桥

为减少“有限-T C lane 和 ground-state F lane 分开”之外仍未写清的桥接依赖，新增一个**纯代数的条件误差式**；它不变更任一 lane 的主 estimand，也不使用真实或 sealed loops。按当前 C 约定
\[
\chi_C(R,T)=\log W(R+1,T)-\log W(R+1,T+1)
            -\log W(R,T)+\log W(R,T+1)
\]
（代码中的 R=2,T=5 正是 W(3,5), W(3,6), W(2,5), W(2,6) 四格的 signed log stencil）。假设每个正 loop mean 可写成
\[
W(R,T)=A_R e^{-E_0(R)T}\,[1+r_{R,T}],\qquad 1+r_{R,T}>0 ,
\]
并定义 δ_{R,T}=log(1+r_{R,T})。把四格直接代回，不需要假设各格独立，就有
\[
\chi_C(R,T)=F_0(R+\tfrac12)
+\delta_{R+1,T}-\delta_{R+1,T+1}
-\delta_{R,T}+\delta_{R,T+1},
\quad F_0=E_0(R+1)-E_0(R).
\]
因此若一张**同时有效**的 deterministic/coverage receipt 给出四格 |δ_{R,T}|≤b_{R,T}，则
\[
|\chi_C-F_0|\le b_{R+1,T}+b_{R+1,T+1}+b_{R,T}+b_{R,T+1}.
\]
如果 receipts 是相对 correlator envelope |r|≤ε<1，可取 b=−log(1−ε)；若能证明纯正谱激发且没有有限-Nt backward、mixed 或 source-insertion 误差，则 r≥0 可用更紧的 b=log(1+ε)。后一个正性条件不能从 synthetic positive-spectrum fixture 外推到真实有限-Nt two-sector trace。

文字流：同一 paired loop means -> 正性与四格 source identity -> 对照 ground-state A exp(-E0 T) 定义四个 log residual -> 按 C signed stencil 组合 -> 四个同时污染界之和 -> 与 positive reference-force lower bound 及统计/fit/kernel/model 预算合并。C lane 仍报告有限-T Creutz 数值；上式只在需要解释“离基态力多远”时提供条件桥，不能用它替代 C 的 MBB 区间。F lane 的 primary 仍由 ground-state spectrum 拟合 E0(R) 后构造离散静态力；finite-T Creutz 是独立 cross-check，不能单独校准 F 的谱拟合、q/h/x 或 reference force。

**边界和执行方案：**该不等式是从本仓冻结 C 符号公式直接推导的代数恒等式与三角界（代码约定见 [finite_nt_toy.py](finite_nt_toy.py) 与 [force_budget.py](force_budget.py)），不是生产物理证明。真实使用至少要求四格同源 loop bytes/normalization、W>0、ground-state amplitude convention 一致，以及覆盖四格和四个 residual 的 simultaneous receipt；若从 q/h/x 构造 r，要证明它们的拆分含有完整 finite-Nt trace、所有 cross terms 和符号范围，不能把正谱前向 q 的单侧界直接当总 log residual 界。可做的定向 property test 是：随机生成 0≤ε_i<1，枚举四个 r_i∈[-ε_i,ε_i] 的 16 个角点，核对真实 log-stencil residual 被 Σ_i −log(1−ε_i) 包住；对任何 1−ε_i≤0、非正 loop mean、遗漏角点、时间标签错位或失效 coverage hash 必须 fail closed。相关 residual 如有 joint receipt 可解一个共同约束下的 log-extremum 以收紧 bound；在无 joint 数据时不得假定相关性抵消。还须把总绝对界除以独立正的 reference-force lower bound 后再同冻结的相对预算比较，不能先对有符号项平均后声称更小误差。

本节未新增代码、未运行测试、未读取数据；只是有条件的公式与下一步 property-test 规格。producer 的 source/sink/insertion/boundary-trace 约定、有限-Nt h/mixed x 与遗漏态上界、四角同时覆盖、matched Nt=16/32 F matrices、独立 positive reference-force lower bound 和总误差预算仍缺。C finite-T Creutz 与 F ground-state static force 均保持 NOT_READY/UNCERTIFIED，F=GROUND_STATE_FORCE_UNCERTIFIED，physical_score=null，sealed inputs closed。

#### 实现补充：四格 Creutz log-residual 条件界（2026-12-03）

上节先记录推导和测试规格；随后已实现 [creutz_ground_state_bridge.py](creutz_ground_state_bridge.py) 与 [定向测试](../../tests/test_wilson_creutz_ground_state_bridge.py)。helper 严格接收四格、每格 ε∈[0,1)，用稳定的 −log1p(−ε) 算每格 log-residual 上界并求总绝对力偏差界；可选地除以正的 reference-force lower bound。它明确返回 CONDITIONAL_NOT_CERTIFIED 与 physical_score=null。对 ε≥1、负值、非有限数、缺角点和非正 reference-force 失败关闭。

测试枚举 signed stencil 四个 ε 的 16 个端点组合，逐一构造正的 W=A exp(−E0 T)(1+r)，核对 Creutz−[E0(R+1)−E0(R)] 落在总界内；另检查 ε=nextafter(1,0) 仍有有限上界。定向回归 **7 passed**；py_compile 和 git diff --check 通过。这个测试验证公式/helper 的条件数学接线，不证明任何真实 q/h/x 界、同时覆盖、正谱或生产 source convention；物理门与封存状态不变。

Wilson 当前 CPU 回归复核：`python -m pytest -q tests/test_wilson*.py --tb=short`，**566 passed in 74.41 s**（包含新增 Creutz log-residual helper 的 7 项定向回归）。全部是软件/合成测试；有限-T Creutz 与基态静态力的生产 source、污染覆盖和 error-budget gates 仍未关闭。

### 2026-12-03 C finite-T Creutz 的带符号 log-residual 外界

在现有 `creutz_ground_state_log_residual_bound` 上补上其 property-test TODO：若四格相对污染满足 `|r_i|<=epsilon_i<1`，则 `delta_i=log(1+r_i)` 的自然区间是
\[
\delta_i\in[\log(1-\epsilon_i),\log(1+\epsilon_i)],
\quad b_C=\delta_1-\delta_2-\delta_3+\delta_4.
\]
因而可直接外包带符号有限-T Creutz bias，而不必先把每格都放宽成对称 `|delta_i|<=-log(1-epsilon_i)` 再做三角求和。helper 使用 `mpmath.iv`，把输入 binary64 epsilon 按精确 dyadic 比值读入；四个 log 区间按 `(+,-,-,+)` 组合，最后对 binary64 端点用 `nextafter` 向外。返回 `signed_force_bias_interval` 和其最大绝对端点；旧的 `absolute_force_bias_bound` 仍给出 outward symmetric fallback，便于和旧 gate比较。若有独立正的 reference-force LCB，也同时给带符号区间及绝对界的相对误差外包络。精确全零 epsilon 被单独保留为 `[0,0]`，不制造人为 subnormal 误差。

对四格 `epsilon=[.02,.05,.03,.01]`，同一输入下 symmetric fallback 为 `0.1120055450`，带符号外界为 `[-0.1086020096,0.1115054600]`，最大绝对 bias 收紧到 `0.1115054600`；除以 `F_ref>=0.2` 后分别为 `0.5600277252` 与 `0.5575273001`。较大的压力例 `epsilon=[.4,.2,.15,.05]` 中对称上界 `0.9477813990`、带符号区间 `[-0.8842024173,0.7709248816]`，最大绝对界 `0.8842024173`。这是利用对数正负方向不对称的确定性收紧，不使用 residual 相关性、统计相消或独立性；对任意 joint residual 子集仍然有效，因为该区间外包整个四维 marginal box。

文字流：`四格同时相对误差上界 epsilon -> exact-dyadic mpmath.iv 计算 log(1-epsilon)/log(1+epsilon) -> signed stencil (+,-,-,+) 的 outward interval -> 与对称三角 fallback 比较 -> 除以独立正 reference-force 下界 -> 条件误差预算；无同时 coverage/source receipt 时依然 ABSTAIN`。原四格 16 个 epsilon 端点组合继续逐一验证 Creutz-ground-state 差落在区间内，near-one / invalid / zero cases 仍 fail/retain correctly；定向测试 **7 passed**，`py_compile` 和 `git diff --check` 通过。

**下一步与限制：**这一确定性区间只把已给定的四个同时 epsilon 外包得更紧；不会从当前 C MBB 或 development split 估计 epsilon，也不证明其 alpha/Markov coverage。若未来 producer receipt 直接给出 `delta` 的 joint affine/ellipsoid constraints，可在同一 signed stencil 上对该可行域做 outward linear optimization，再与当前 box 区间求交；需用 exact-rational/verified LP 边界和 coverage ledger 绑定。没有 joint receipt 时继续使用全 marginal box，不依据经验 covariance 主张抵消。C 仍以冻结的有限-T Creutz 主估计量为准，F 仍单独报告基态静态力；二者 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

实现该扩展后的完整 Wilson CPU 回归 `python -m pytest -q tests/test_wilson_*.py --tb=short`：**566 passed in 85.78 s**；新增的带符号 Creutz helper 7 项定向测试通过。它验证的是输入 epsilon 条件下的区间运算，不包含任何生产 loops、独立污染界、simultaneous coverage 或 F 谱/热污染证据。

### 2026-12-03 C-lane 联合 signed-log 约束的精确有理数 LP

已在 [`creutz_ground_state_bridge.py`](creutz_ground_state_bridge.py) 加入 `exact_joint_creutz_stencil_extrema`，并让 `creutz_ground_state_log_residual_bound(..., joint_delta_constraints=...)` 可选地接收四个 `delta_i` 的同时 affine slab。变量顺序固定为 `(R+1,T), (R+1,T+1), (R,T), (R,T+1)`，目标系数是 `c=(+1,-1,-1,+1)`，即有限-T Creutz bias `c·delta`。约束格式为 `lower <= coefficients·delta <= upper`，最多 8 条；每个端点/系数是整数、`Fraction`、`Decimal`、十进制/分数字符串，或按其**精确 binary64 dyadic 值**解释的 float。由 epsilon 算出的 log 区间先做向外 binary64 包络，再作为 exact-dyadic box 输入 LP。

求解将四个 box interval 和每条 slab 展成 `A delta <= b`，在 `Fraction` 上枚举所有四行活动集、精确消元、逐行检查可行性并对 `c·delta` 取端点；重复顶点去重，并输出有理端点、可行 witness、向外舍入 float 区间及枚举数。最多 8 条双侧 slab 时共有 24 个半空间行、`C(24,4)=10,626` 个四行组合。四维 box 保证有界；非空紧多面体即使退化到平面、线段或单点，也有一个活动法向满秩的极点，因此该枚举不会漏掉低维 feasible set。完整枚举无可行极点时，joint 子结果返回 `ABSTAIN_EMPTY_JOINT_LOG_RESIDUAL_SET`；若精确端点超出有限 binary64，则保留 exact rational 端点并标记 float interval 不可用。由 `mpmath.iv` 的 log 端点另构造一个向内舍入的有理子盒；只有 joint slabs 在该子盒内也存在精确 witness，才把 outward LP 区间标作可用 conditional tightening。若 witness 只落在 outward rounding fringe，保留 marginal 输出，并将 joint 分支标为 `ABSTAIN_JOINT_FEASIBILITY_NOT_ESTABLISHED`。这个 witness 只检查与 log box 的数值相容，不认证约束来源或 joint coverage。

合成方法诊断如下（没有使用当前 C-loop 样本）：

| 输入多面体 | signed stencil 精确区间 | 诊断覆盖 |
|---|---:|---|
| `[0,1]^4`，无额外 slab | `[-2,2]` | 16 个 box 顶点；70 个四行组合 |
| `[0,1]^4` 且 `sum(delta)=1/2` | `[-1/2,1/2]` | 4 个可行极点；原 box 没有任何角点满足等式 |
| `[0,1]^4` 且 `-1 <= delta1+delta2+delta3 <= 0` | `[0,1]` | 隐含低维线段，2 个极点 |
| `[0,1]^4` 且 `delta1=delta2`, `delta3=delta4` | `[0,0]` | signed stencil 在受限集合上恒为零 |
| `delta=(1,0,0,0)` | `[1,1]` | singleton feasible set |
| `[0,1]^4` 且 `delta1=nextafter(1,+inf)` | `ABSTAIN_EMPTY_JOINT_LOG_RESIDUAL_SET` | exact dyadic 空交集 |
| 含 `2^-80` 系数的等式近共线系统 | `[-3/4,-3/4]` | 不依赖浮点 rank 容差 |

文字流：`同时 source/coverage receipt -> outward log box + certified inward sub-box -> Fraction joint feasibility witness -> outward-box active-set LP -> exact signed stencil endpoints -> reference-force normalization -> coverage/physics gate`。当前脚本只实现中间的条件数学边界；它不会认证 receipt、source identity、四角同时覆盖或约束系数的物理来源，也不从经验协方差估计抵消。若 future receipt 与向内 log 子盒不相容，joint 结果弃权，不能覆盖或替换原 marginal box 结果。当前 API 只接受 affine slabs；ellipsoid receipt 需要另外实现并验证 quadratic solver/dual，或先给出可证明的 outward-polyhedral outer approximation，不得直接用样本协方差矩阵当作认证约束。

另修正 signed relative bias 的语义：若只知 `F_ref >= L > 0`，而 signed bias 为 `[m,M]`，则对实际未知参考力的统一外包是 `[min(0,m/L), max(0,M/L)]`。代码保留 `signed_relative_force_bias_interval_at_reference_lower` 展示在 `F_ref=L` 时较窄的归一化；joint 单边例也同时输出这两种形式。例：合成约束固定 `delta=(0.01,0,0,0)`，则 bias 是 `0.01`；`L=0.25` 时在下界处为 `[0.04,0.04]`，但对任意 `F_ref>=L` 的区间只能写 `[0,0.04]`。

定向测试 `tests/test_wilson_creutz_ground_state_bridge.py` **12 passed**，包括全部上述退化、空集、近奇异和外向转换夹具、最多 8 条 slab 的 10,626 组合路径、outward-fringe-only slab 的 joint 弃权、坏输入拒绝、signed relative 归一化及主 bridge 接线；最终 `py_compile`、`git diff --check` 通过。加入向内子盒 feasibility check 后完整 Wilson CPU 回归 `python -m pytest -q tests/test_wilson_*.py --tb=short` **571 passed in 98.18 s**。测试验证代码对给定有理多面体的运算，不构成 C-lane simultaneous coverage、物理 contamination bound 或 F-lane 谱/热污染证据。

**交给后续 producer/reviewer 的具体工作：**给四格 `delta` 联合约束时同时附 source/normalization identity、joint coverage 声明、端点/系数舍入规则和不可变 receipt hash；复算每条约束与已核验 marginal box 的交集。满足这些来源与 simultaneous-coverage gate 后才可把 joint LP 作为 conditional tightening，与 marginal interval 并排报告；缺失、冲突或不能审计时继续用独立有效的 marginal envelope 并将物理结论置为 `NOT_READY/UNCERTIFIED`。C 的有限-T Creutz primary、F 的基态静态力 lane、`physical_score=null` 和 sealed-input closure 均不变。

### 2026-12-03 C-lane joint ellipsoid signed-stencil support

完成上一节指出的 joint ellipsoid 条件边界：[`creutz_ground_state_bridge.py`](creutz_ground_state_bridge.py) 新增 `exact_ellipsoid_creutz_stencil_extrema`，主 `creutz_ground_state_log_residual_bound` 可选接收 `joint_delta_ellipsoid={center, shape_matrix}`，并与已有 marginal signed-log interval 及通过 inward-feasibility gate 的 affine-LP interval 求交。这里 `Q` 明确定义为 shape matrix：

```text
delta = center + Q^(1/2) z,  ||z||_2 <= 1
min/max c·delta = c·center ± sqrt(c^T Q c),  c=(+1,-1,-1,+1)
```

输入端点按 exact Fraction 解析，矩阵必须对称；对 4×4 实对称矩阵的全部 15 个 principal minors 作精确非负检查，以包含 PSD 的低秩/退化情形。支持半径平方保持 exact rational，平方根由 `isqrt` 建立 192-bit dyadic 上下夹并向外转换 binary64。`Q` 是几何 shape 而非协方差；置信半径因子必须由 producer 明确折入 `Q`，helper 不替 producer 推断覆盖率。不同外包络的标量投影可安全相交，但当前不证明底层 delta 集的交集非空，结果明确写 `intersection_feasibility_checked=false`。

合成图文报告 [`creutz_ellipsoid_support_20261203_v1/`](creutz_ellipsoid_support_20261203_v1/README.md) 及 runner [`creutz_ellipsoid_support_diagnostic.py`](creutz_ellipsoid_support_diagnostic.py) 展示三种投影：四格 `epsilon=.02` 的 marginal box 为 `[-0.08001067,0.08001067]`；`Q=I/10000` 的 ellipsoid 为约 `[-0.02,0.02]`；`Q=11^T/400` 的 common-mode rank-one 椭球被 Creutz signed stencil 精确消去，投影为 `[0,0]`。把零形状椭球移到 `center=(1,0,0,0)` 后与 marginal 投影不相交，状态为 `ABSTAIN_DISJOINT_OBJECTIVE_OUTERS`。

![Marginal box 与 joint ellipsoid 的 signed Creutz 投影](creutz_ellipsoid_support_20261203_v1/ellipsoid_support.png)

定向 bridge/ellipsoid/图文 hash 回归 **15 passed**；包含精确 PSD 与非对称拒绝、低秩精确消元、sqrt outward bracket、与 marginal 投影相交/冲突弃权及 artifact SHA 校验。报告 source/artifact hashes 与图均核验。上述只是给定理想椭球后的条件支持函数，不建立四个 loop residual 的来源、椭球覆盖率、与 marginal receipt 的 simultaneous validity、相关残差的独立性，也未读取 C/F 物理 loops。下一步 producer 必须提供同一四格/source/normalization 的椭球定义、shape/covariance 约定、置信半径、joint coverage 或显式 alpha 分配及不可变 hash；然后对照 source-bound marginal boxes 与 joint polytope，审计 delta-space feasibility。没有这些 receipts 时不使用椭球收紧物理结论。C 仍以有限-T Creutz 为 primary，F 仍以基态静态力单独建模；两 lane 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`、sealed inputs closed。


### 2026-12-04 C-lane ellipsoid × delta-polytope 的可行性与外包络

补上上一节留下的 delta-space 几何边界：[`creutz_ground_state_bridge.py`](creutz_ground_state_bridge.py) 新增 `exact_ellipsoid_polytope_creutz_stencil_extrema`，并由 `creutz_ground_state_log_residual_bound(..., joint_delta_ellipsoid_intersection=...)` 接入。给定 exact-rational 椭球 `δ=μ+Q^(1/2)z, ||z||₂≤1`、四个 signed-log delta box、最多 8 个 affine slabs 和有理 support directions，对每个方向 `v` 加入

```text
v·δ ∈ [v·μ − sqrt(vᵀQv), v·μ + sqrt(vᵀQv)]
```

其中半径用 `isqrt` 的 dyadic rational **上界**，所以每一对线性 cut 都向外包住椭球。随后在 box + slabs + cuts 形成的有界 4D rational polytope 上枚举全部四面 active sets，并以 `Fraction` 检验可行性、精确求 signed stencil `c=(+1,−1,−1,+1)` 的 min/max，再向外转 binary64。为限制枚举量，最多 40 个总 halfspaces（最坏 `C(40,4)=91,390` 个 basis）。

可选 `feasibility_witness` 也会被精确检查：令 `x=δ−μ`，对可能奇异的 PSD `Q` 解 `Qy=x`；无解表示 `x` 不在椭球 range，若有解则 `x·y` 与 null-space 选择无关，且 `xᵀQ⁺x=x·y≤1` 才接受为椭球内点。该 witness 还必须落在 delta box 并满足每条 affine slab。无 witness 时 solver 只给外包络并保持 feasibility `NOT_CHECKED`；outer polytope 为空时返回 `ABSTAIN_EMPTY_OUTER_POLYTOPE`，表示提供的条件集合互相不相容，不代表物理假设被否定。桥接 reader 只有拿到 exact common witness 才把 `intersection_feasibility_checked` 设为 true；coverage/source validity 始终另行标为未评估。

合成 fixture 固定 `Q=I/10000`、`delta∈[-3/100,3/100]^4`、`sum(delta)=3/200`。只有 ellipsoid objective support 的投影是 `[-0.020000,0.020000]`；用有理方向 `{c, a+c, a−c}`、`a=(1,1,1,1)` 的 outer-polytope 解为 `[-0.013284271247461902,0.013284271247461902]`。独立闭式几何值 `±sqrt(7)/200≈±0.0132287565553` 落在该外界内。精确 witness `delta=(3/800,…,3/800)` 同时满足盒、等式与椭球，二次型恰为 `9/16`。图把基础椭球投影、联合 support-cut 外界与解析交集并排；这只证明给定合成条件集合下的几何收紧。

![椭球与 delta-box/affine-slab 联合约束下的 signed Creutz 外界](creutz_ellipsoid_polytope_20261204_v1/ellipsoid_polytope_support.png)

图文报告、完整 exact endpoints、witness、basis 计数及 source/artifact hashes 在 [`creutz_ellipsoid_polytope_20261204_v1/`](creutz_ellipsoid_polytope_20261204_v1/README.md)。定向回归 `python -m pytest -q tests/test_wilson_creutz_ground_state_bridge.py --tb=short`：**18 passed in 0.69 s**；覆盖秩亏 witness、越界/非 inward-log-box witness 拒绝、空 outer 弃权、bridge 接线、artifact hashes 和图生成。新增模块与测试 `py_compile`、`git diff --check` 通过。这里仍没有 production loop、独立污染界、simultaneous coverage、物理 `Q`/radius receipt 或 F-lane 谱/热污染证据；`physical_score=null`，sealed inputs closed。

**给下一 producer/reviewer 的具体工作：**在一个不可变 source snapshot 中同时绑定四个 loop 的 `(R,T)` 顺序与归一化、marginal log-residual box、affine slabs/椭球 `Q` 的 shape-vs-covariance 定义、所有置信半径和共同 coverage/alpha ledger；用同一 package 给出可验证 delta witness，或接受 solver 明确的 `NOT_CHECKED`。按 producer 的误差模型生成并记录 support directions，保留完整 planned/failed denominator；若 exact outer polytope 为空，先审计约定/source，不得映射为物理 fail。外界只有在 source identity 与 simultaneous coverage 成立后才可用于 C-lane 条件 tightening。C 的 primary 仍是有限-T Creutz；F 仍是独立基态静态力，必须另给谱/热污染界和误差预算。两 lane 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`、sealed inputs closed。

### 2026-12-04 C-lane support-direction 精度/成本敏感性

在上一节 fixed-direction exact outer polytope 上，继续检查 support-cut 方向对紧度的影响。更新 [`creutz_ellipsoid_polytope_diagnostic.py`](creutz_ellipsoid_polytope_diagnostic.py)，新增[图文报告 v2](creutz_ellipsoid_polytope_20261204_v2/README.md) 与回归 [`../../tests/test_wilson_creutz_ground_state_bridge.py`](../../tests/test_wilson_creutz_ground_state_bridge.py)。沿用完全相同的 synthetic `Q=I/10000`、`δ∈[-3/100,3/100]^4`、`sum(δ)=3/200` 和 exact witness；先保留 baseline `{c,a+c,a−c}`，再增加六个 rational directions `a±λc`，`λ∈{7/8,8/9,22/25}`。这些 λ 只针对该闭式 fixture 中的活跃方向系数 `sqrt(7)/3` 取有理近似，不是从 production residual 拟合或选择的方向规则。

基线外端点比解析 `sqrt(7)/200` 多约 `5.55147e−5`；九方向外端点 excess 降到 `1.76362e−8`，约紧 **3147.8 倍**。两者均为 outward outer bound，解析区间仍被细界包住。代价是 exact active-set basis 数由 `1,820` 增至 `20,475`，即该 4D enumeration 约增 11.25 倍；图左并列 marginal ellipsoid、基线、细化和解析区间，图右画端点 excess 的对数轴及 basis 代价。数据流：`同一 Q/box/slab/witness -> baseline rational directions -> add predeclared rational directions near synthetic tangent -> exact Fraction LP -> 对比外端点余量与 basis 计数 -> source/coverage gate 保持外置`。

定向 `tests/test_wilson_creutz_ground_state_bridge.py --tb=short` **18 passed in 1.37 s**；包含 refined interval 包含解析几何参考、外 excess 收紧、成本计数、输出图和 artifact hash 检查。`py_compile` 与 `git diff --check` 通过。该比较只证明指定合成椭球/平面上的几何 tradeoff；没有缩小真实有限-T Creutz 误差，也不替代 source identity、joint coverage、生产 direction set 或 F-lane ground-state static-force 污染界。后续 producer 应依据其已覆盖的 source-bound joint set 设计并固定 rational support directions，再报告其 exact basis budget；若达到预算而区间仍太宽，应保留较宽 outer bound或显式 abstain，不能据合成方向取得 physical GO。C 仍以有限-T Creutz 为 primary，F 仍单独报告基态静态力；两 lane 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 C-lane objective-face 自适应 rational support cuts

上一节留下的数值问题是：support directions 如果必须手工挑，方向精度和 LP basis 成本之间没有可复用的停止规则。新增 [`refine_ellipsoid_polytope_creutz_stencil_extrema`](creutz_ground_state_bridge.py)，并在主 bridge 的 `joint_delta_ellipsoid_intersection.adaptive_refinement` 中提供可选入口。每轮先用 exact `Fraction` LP 枚举当前最小/最大 objective face 的所有顶点，取各面的有理质心；质心在椭球外时，正定/在 range 情况用 `Q⁻¹(δ−μ)`，奇异且在 range 外时用精确 null-space 方向生成分离 cut。support 半径仍用 dyadic upper bracket 向外取整，所以每一轮的 outer interval 都保持有效。若给了 exact feasible witness，则沿 witness 到质心作有理二分，保留精确验过的椭球内点，得到 inner objective range；按双方 gap、round budget 或最多 40 个总 halfspaces 停止。`max_rounds` 是 cut 轮数，`rounds_used` 包含初始 LP solve。

图文报告和哈希文件在 [`creutz_ellipsoid_polytope_20261204_v3/`](creutz_ellipsoid_polytope_20261204_v3/README.md)，runner 为 [`creutz_ellipsoid_polytope_adaptive_diagnostic.py`](creutz_ellipsoid_polytope_adaptive_diagnostic.py)。沿用此前相同 synthetic `Q=I/10000`、box、`sum(δ)=3/200`、signed stencil 和 witness，并与固定三方向及上一节手选九方向作对照。固定三方向的最大端点 excess 为 `5.5514692e−5`、1,820 个 active-set bases；手选九方向为 `1.7636217e−8`、20,475 bases。objective-face adaptive 从三方向开始，3 次 exact LP solve 后用 7 个方向达到 `1e−8` gap；最大端点 excess 是 `9.0181335e−14`、inner/outer gap 是 `9.0181527e−14`，用了 10,626 bases。相对固定三方向和手选九方向的端点 excess 分别缩小约 `6.16e8` 和 `1.96e5` 倍。解析端点 `sqrt(7)/200` 的包含性不是靠浮点判断：报告对 exact rational outer endpoints 平方并与 `7/40000` 比较。图右的 basis 数是精确枚举组合数这一成本 proxy，不是 wall-clock benchmark。

![Wilson C-lane adaptive exact support refinement](creutz_ellipsoid_polytope_20261204_v3/adaptive_support_refinement.png)

测试覆盖正定椭球的 exact containment/gap 单调收紧、秩亏椭球的 null-space cuts、bridge 可选接线、图文/hash，以及无可行 witness 和 `max_rounds=0` 时保留有效外界。定向 `python3 -m pytest -q tests/test_wilson_creutz_ground_state_bridge.py --tb=short` 为 **22 passed in 3.41 s**；完整 `python3 -m pytest -q tests/test_wilson_*.py --tb=short` 为 **581 passed in 76.11 s**（2026-12-04）；模块和 runner `py_compile` 通过。rank-one common-mode fixture 的 signed stencil 最终精确为 `[0,0]`。这些都是合成几何与软件证据；没有生产 loop、不可变 source/normalization receipt、joint coverage/alpha ledger、实测 `Q` 语义或独立 C/F contamination bounds，不能用作真实有限-T bias 或物理力误差。

**下一步 producer/reviewer 仍需交付：**同一 immutable snapshot 对应的四格 `(R,T)` 顺序与 normalization、source-bound marginal log-residual box、affine slab 和 `Q` 的 shape/covariance/coverage 定义、joint coverage 或 alpha ledger、失败 denominator 与独立 reviewer；确认这些约束来自同一 source 后才可运行自适应 cuts，并在 receipt 中固定 `max_rounds`、gap tolerance、方向上限及是否有 exact witness。若方向或 40-halfspace budget 耗尽仍未达 gap，保留当前 valid outer interval 并显式记为预算未达，不得把 witness 几何可行性当覆盖率。F lane 仍须单独取得 ground-state 谱/热污染界和 force-unit error budget。C/F 均保持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-04 理论输入收敛：固定 C 主点、F 误差预算和污染区间

本节将已选的两条 estimand 转成 production intake 合同；下列数值是**事前设计门**，不是已达到的误差，也不解除 GPU/data/sealed gates。

**C lane 主估计量冻结：**absolute finite-`T` Creutz `chi_stout(R=2,T=5)`，kernel `spatial_stout_rho0.10_n5`，先对同一配置/计划 ensemble 求四个 loop means，再取正 means 的 log：

```text
chi = -log( Wbar(3,6) Wbar(2,5) / [Wbar(3,5) Wbar(2,6)] )
```

四格按 `(R,T)` 和 kernel 在同一 source snapshot 绑定。固定 `alpha_C=.025`；paired circular MBB 主 `L=5`，敏感度 `L=2,10`，各 10,000 draws，`seed=20261125+L`，三种长度区间取 hull；任一必要 loop mean 非正/非有限即 draw invalid，invalid fraction `>1%` 或最终 Creutz 区间 half-width `>.02` 则弃权。确定性 outward mean-box 直接包进每个 draw 的 Creutz 值；四个正 mean 的几何半宽准确为 `0.5*sum_i log(U_i/L_i)`。若四角各有相同相对 half-width `e`，充足条件是 `4*atanh(e)<=.02`，即 `e<=tanh(.005)≈0.0049999583`；这只是可用的单项 preflight 上限，若还要给 sampling/statistical uncertainty 留空间，最终含全部来源误差的 hull 仍必须通过 `.02` 门。覆盖若是随机而非确定性，应先在 C lane alpha ledger 中计费，不能把 mean-box 算术当作 coverage receipt。C lane 报告的是有限时间 Creutz；不得将它重命名为基态力或用 F 的谱拟合替换。

**F lane primary 与预算冻结：**绝对 stout ground-state discrete force
`F0_stout = U0_stout(R=3)-U0_stout(R=2)`，midpoint `R=2.5`，单位 `a_s*a_t*F`；identity corners 只作 shared-spectrum/overlap consistency diagnostic。采用 v2 contract 的 `alpha_F=.025`，其中统计 `.0125`、系统 `.0125`；primary interval 与正 reference-force lower-bound 各 `.00625`。统计半宽最多为正 reference-force 的 `5%`；系统分项 `q<=1.5%`、`h<=1.5%`、`x<=1.0%`、spectral-model truncation `<=1.0%`，线性相加 systematics `<=5%`、总线性误差 `<=10%`。保留 28 个 systematics cells、每 cell `alpha=0.00044642857142857147`，同一 alpha 不得在 q/h/x 与联合力界中重复使用。没有独立正的 `F_ref` simultaneous lower bound 时，任何绝对污染界不能转成 relative force error，F 必须弃权。

**可直接用于 source-bound shadow 的正谱收紧：**仅在 finite-`N_t` 正 transfer-trace 分解、正系数、端点约定和四格同时覆盖被独立审阅后，写
`C_R(T)=C_R^(0)(T)[1+q_R(T)+h_R(T)+x_R(T)]`。正前向谱给 `0<=q_R(6)<=q_R(5)`；正 backward thermal sector 给 `0<=h_R(5)<=h_R(6)`；mixed `x` 无时间单调性，必须分别保留其两时 upper bounds。令

```text
D_R = log[(1+q_R(5)+h_R(5)+x_R(5)) /
          (1+q_R(6)+h_R(6)+x_R(6))]
```

若同时上界为 `Q_U(R,5), H_U(R,6), X_U(R,5), X_U(R,6)`，代数上有
`D_R in [-log1p(H_U(R,6)+X_U(R,6)), log1p(Q_U(R,5)+X_U(R,5))]`。因此 `D_3-D_2` 的力污染区间为

```text
[-log1p(H_U(3,6)+X_U(3,6)) - log1p(Q_U(2,5)+X_U(2,5)),
 +log1p(Q_U(3,5)+X_U(3,5)) + log1p(H_U(2,6)+X_U(2,6))]
```

在仅声明这些单调关系和逐项上界的集合内，两端都可达到；它比“只用 q 单调、把 h+x 当无方向正项”保守包络少计不必要的 `h(5)`。若 source 只给 `h+x` 联合上界，不得拆出 `h` 的单调性来收紧；改用已有 joint `q+(h+x)` 区间。任何 `q/h/x` 上界必须来自相同 `(R,T,kernel,normalization)` source 和同一 28-cell alpha ledger。此区间只约束有限-`T` effective-energy proxy；要用于 `U0` 的谱拟合误差预算，还须给出 estimator-specific bridge 或把剩余差额计入 model-truncation 项。不能用正谱 synthetic fixture 证明真实 endpoint/transfer factorization，也不能以该公式替代 matched `N_t=16/32` 的 3×3 source matrices、simultaneous coverage、独立 reviewer、fit-failure denominator 或 positive-force lower bound。

chain gap 也采用明确的适用条件：连续状态空间 pseudo-gap estimator 需 transition kernel 满足唯一 invariant law、每步 Lebesgue 绝对连续、Lipschitz transition density 和某个多步密度的 uniform positive lower bound；若实际 Metropolis/HMC chain 的拒绝步以正概率保持原构型，原子质量违反每步绝对连续，不能直接套用。之后只收真实 updater 支持的 minorization/contraction、经证明的有限依赖/依赖图或真正独立 full-run receipt；ESS、稀疏保存、删拒绝重复态都不能替代。假设出处：[Karagulyan, Kasprzak & Alquier, arXiv:2610.20007v2](https://arxiv.org/abs/2610.20007v2)。

文字流程：`source-bound four C means -> positive-log interval + paired MBB hull -> alpha_C/.02 precision gate`; `matched F 3x3 matrices (R=2,3; Nt=16/32) -> joint two-sector spectrum -> source-covered Q/H/X + model truncation -> optional monotone D3-D2 shadow -> positive F_ref lower bound -> 5% stats + 5% systematics -> 10% total gate`。任何未覆盖 corner、非正均值、fit 不收敛、alpha ledger 冲突或谱假设未审阅均保留 denominator 并 `ABSTAIN`。

**下一执行者工作包：**不再新增同族 synthetic extrema。C producer 交付 ordered four-loop source bytes、同配置 IDs/normalization、outward positive-mean boxes、MBB planned/invalid draws 与 gap/coverage/reviewer receipts，然后产生四角+Creutz/hull 图。F producer 交付 `R=2,3`、identity/APE/stout 的完整 `3x3` `N_t=16/32` matrices 和有序 IDs；沿 `t0=1,td=2,t=3..7,tmin=3,4,5,2/3-state` 冻结合同输出 `q/h/x` simultaneous intervals、model truncation 与 `F_ref` lower bound，图示 `q/h/x` upper envelopes、F interval/预算和所有失败样本。满足门前依旧 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 F-lane q/h 单调性 joint-force 界（合成 CPU）

在不读取 Wilson loop 或 sealed split 的前提下，把上节已冻结的正谱关系实现为独立代数 helper：[`force_budget.py`](force_budget.py) 中的 `propagate_absolute_force_budget_with_monotone_qh_joint_log` 接受四角顺序 `[R2_T5,R2_T6,R3_T5,R3_T6]` 的非负 `q/h/x` simultaneous upper bounds。仅在正 transfer-spectrum 与源汇约定被独立确认后，使用 `q(6)<=q(5)`、`h(5)<=h(6)`；`x` 只假设非负，不假设时间单调。令

```text
D_R = log[(1+q5+h5+x5)/(1+q6+h6+x6)]
```

令 `b=h6+x6`。分子至少为 `1+q6`，且 `b<=H6+X6`，故
`(1+q6)/(1+q6+b) >= 1/(1+b) >= 1/(1+H6+X6)`；又因分母至少为
`1+h5`、分子至多为 `1+Q5+h5+X5`，有
`(1+Q5+h5+X5)/(1+h5) <= 1+Q5+X5`。所以

```text
D_R in [-log1p(H6+X6), log1p(Q5+X5)]
Delta_force = D_3 - D_2
  in [-log1p(H36+X36)-log1p(Q25+X25),
       +log1p(Q35+X35)+log1p(H26+X26)]
```

每项仍有独立分量 screen：q 用 T=5 的前向谱界，h 用 T=6 的反向热谱界，x 沿用两时无单调界；joint force interval 只替代总系统误差的分项相加，不能改变 q/h/x 各自的门限，也不重复消耗 28-cell alpha。helper 明示 `physical_score=None` 与 `CONDITIONAL_NOT_CERTIFIED_REQUIRES_SPECTRAL_RECEIPTS_AND_REVIEW`，不自行验证谱假设、覆盖率或 estimator bridge。

新增 [`monotone_qh_joint_force_budget_diagnostic.py`](monotone_qh_joint_force_budget_diagnostic.py)、[`test_wilson_monotone_qh_force_bound.py`](../../tests/test_wilson_monotone_qh_force_bound.py) 和[图文报告](monotone_qh_force_budget_20261204_v1/README.md)。固定 synthetic bounds 下，较弱的 `q` 单调 + `h+x` 非负界为 `[-1.67710,1.67335]`、宽 `3.35045`；加入 `h(5)<=h(6)` 后为 `[-1.37599,1.34911]`、宽 `2.72510`，宽度缩小 `1.2295` 倍。对 seed `20261204` 的 4,096 个正向 `q`、反向 `h`、无时间次序 `x` 压力样本，4,096/4,096 落在 joint interval 内；特意违反 q 或 h 单调性的两项负控均落在宣称区间外。所选边界故意较宽，示例 component/total budget 均未通过，故图和数值只展示代数收紧与前提敏感性，不能解释为合格的物理误差。

![F lane q/h 联合条件界、合成压力样本与门控数据流](monotone_qh_force_budget_20261204_v1/monotone_qh_joint_bound.png)

`python3 -m tasks.wilson_loop.monotone_qh_joint_force_budget_diagnostic` 写出 4,096/4,096/0/0（planned/valid/failed/abstained）；图文、summary、PNG 的 artifact SHA 与 helper/runner/test source SHA 固定在该目录。新增定向测试在 source-hash refresh 后 **13 passed in 0.63 s**；完整 Wilson CPU 回归 `python3 -m pytest -q tests/test_wilson_*.py --tb=short` **594 passed in 88.26 s**，之后只清理测试文件末尾空行并复跑定向 13 项。三个 Python 文件 `py_compile` 与 `git diff --check` 通过。生产测量输入为 0/0/0/0；F certification gate 为 1/0/0/1，`physical_score=null`。

**2026-12-04 测试精简复核：**删除 `tests/test_wilson_monotone_qh_force_bound.py` 中独立的 1,500 draw 随机谱循环；诊断 runner 已完成相同的正谱压力采样，报告烟雾测试仍验证分母、图、源/hash 与 no-clobber。解析端点、单调性负控、输入拒收和报告烟雾测试保留。精简后定向回归 **12 passed in 0.75 s**，Wilson task suite `python3 -m pytest -q tests/test_wilson_*.py --tb=short` **593 passed in 111.24 s**。既有 v1 报告与其 generation-time test source hash 保留为历史记录，没有改写旧 artifact。

**2026-12-04 当前 checkout 的 Wilson 数组输入复核：**仅检查 `tasks/wilson_loop` 与 `results/wilson_loop` 的文件名、后缀和最近父目录 README，排除 `sealed/validation/holdout/confirmation/private` 路径；未加载任何数组 payload。任务目录有 322 个数组文件，最近 README 将其中 321 个归为 synthetic/fixture/toy 诊断；余下 1 个归入 D0–99 `RETROSPECTIVE_DEVELOPMENT_ONLY_NOT_CONFIRMATION`。`results/wilson_loop` 未发现数组文件。文字流：`322 task arrays -> README lineage classification: 321 synthetic diagnostics + 1 consumed development artifact -> 0 result arrays -> no matched production C calibration or Nt=16/32 F package in this checkout`。这仅说明当前 checkout 可见内容，不能推断外部获准存储；也不能把旧 D0–99 数据改称独立 calibration。

**2026-12-04 测试精简。** 删除 `test_wilson_c_lane_fixed_midpoint_pilot.py`（C lane 已选 finite-$T$ Creutz/MBB，固定中点 Taylor pilot 不再参与合同）与 `test_wilson_f_lane_joint_spectral_stress_diagnostic.py`（该 GLS stress route 仅为已归档的欠覆盖反例，不是当前 F gate）。保留对应生成脚本和图文报告；保留当前 C source/coverage、F `3×3` reader、谱门、q/h/x、失败分母、force bridge、identity 正尺度与独立 review 回归。未运行测试；报告历史 hash 不变，两个物理 lane 仍未认证。

**下一步 producer/reviewer 工作：**从同一个不可变 snapshot 提供匹配的 `(R,T,kernel,N_t)`、源汇及 normalization；确认 q/h/x 定义来自正 transfer trace，并逐项检查 q 前向与 h 反向谱单调条件；为 24 个 q/h/x cells 使用同一 28-cell alpha ledger 给出 simultaneous intervals 和失败拟合 denominator。若只能给 `h+x` 联合界、不能分别证明 `h(5)<=h(6)`，必须退回已存在的 q+(h+x) joint helper。即使这些代数门通过，仍要提供有限-T residual 到 `U0` force fit 的 estimator-specific bridge（或把余量计入 spectral-model truncation）、正 `F_ref` simultaneous lower bound、同源配对 statistical interval 和独立 reviewer，之后才可比较真实 force budget。缺一项仍 abstain；不读封存输入、不运行未授权 GPU/QUDA。C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。


### 2026-12-04 F_ref identity-scale 草案（已被 v5 paired-min 取代）

此前草案把 identity proxy 下界与 stout interval 下界分别相减后取最小值，并容许不超过 1% invalid draws。该路线未实现，也不再是执行合同：两个不同统计量的端点不可在没有 joint-coverage 证明时拼接；标量端点也无法给尾分位数的失败值补 worst-completion。当前唯一执行合同见下方 **2026-12-05 F_ref paired-min bridge v5 实现**：每个同块 draw 先取 identity/stout 的最小有限-T 力，三种 block length 分别提交 `.00625` 单侧下端，且 v5 在没有失败值补全证明时要求每长度 invalid 数为零。历史草案不作为证据、覆盖声明或接口要求。

### 2026-12-04 Wilson 公开数据源筛查

为寻找 C 独立校准与 F 匹配 `N_t=16/32` 的原始输入，只查了公开论文/目录元数据；没有下载、解析或读取任何 gauge-field payload，也没有联系数据持有人。

| 来源 | 页面直接支持的事实 | 对当前门的作用 |
|---|---|---|
| [arXiv:hep-lat/0506031](https://arxiv.org/abs/hep-lat/0506031) 的论文与 PDF | 报告 quenched SU(3) Wilson action；表中有 `β=6.0, 16^4, 1000` configurations；正文称使用 Cabibbo–Marinari heatbath 与 Creutz over-relaxation，并在测量间隔 100 sweeps。论文没有给出这些 gauge links 的下载 manifest 或配置 checksum。 | 是 `N_t=16` 的元数据线索，不是原始配置包或 `3×3` 矩阵 receipt。由论文读取到的分析结果不能代替 raw source。 |
| [arXiv:hep-lat/0609016](https://arxiv.org/abs/hep-lat/0609016) 的论文/学位论文表 4.1 | 报告作者生成的 quenched SU(3) Wilson ensembles；`β=6.0` 列有 `16^4`（40 confs）、`32^4`（40）、`48^4`（20），及 `24^3×48`、`32^3×64`、`16^3×128` 等几何，但没有 `16^3×32` 这一匹配项。正文只说明另一组 dynamical QCDSF 配置由 ILDG 提供。 | 进一步核对了一个真实 `N_t=16` 元数据样本，但并未给出同一 `L=16` 的 `N_t=32` raw pair，也没有本任务所需的原始 gauge package；不能把论文图表当输入。 |
| [DESY Shared Lattices](https://www.desy.de/user/projects/Lattice/SharedData.html) | 页面自称历史共享清单，注明资料“可能可用”并需联系持有人；quenched 项列出 `16^3×32, β=6.0, 149` configurations（Kogut et al.）和 `16^3×24, β=6.0, 100` configurations（Kilcup et al.）。页面标记的最后更新为 1996-12-16，未提供可核验的文件 manifest。 | `N_t=32` 的候选来源线索；现状、Wilson plaquette 作用量细节、边界条件、ordered IDs 和实际访问权限均未由该页面证明。不能与前一论文的 `16^4` 条目仅凭相同 `β` 拼成 matched package。 |
| [JLDG ensembles/configurations](https://www.jldg.org/ildg-data/) 与其 [QCDml Faceted Navigation](https://www.jldg.org/facetnavi/) | JLDG 页面列出七组数据，所列条目是近期 full-QCD、clover/domain-wall/overlap 等数据；页面说明数据按 ILDG/JLDG VO 身份访问，faceted catalog 可提供 QCDml 与 LFN。所列七组中没有可直接确认的 quenched Wilson-plaquette `β=6.0`、同一 `16^3` 空间体积且同时覆盖 `N_t=16/32` 的条目。 | 只否定“当前 JLDG 首页所列七组已显式提供目标 pair”这一窄说法；不证明全 ILDG 或外部获授权存储中没有其他 ensemble。Faceted page 在本次文本读取中没有返回可核验的目标 QCDml/ LFNs。 |
| [NERSC Gauge Connection 历史说明](https://www.nersc.gov/assets/Uploads/Elements/FileList/Annual-Reports/2008-2009-NERSC-Annual-Report.pdf#page=89) 与当前域名探测 | NERSC 年报记载 Gauge Connection 曾托管 lattice-QCD 数据。2026-12-04 从当前环境对 `http://qcd.nersc.gov/` 发 HEAD 收到 HTTP 502；对 HTTPS 发 HEAD 时 TLS 连接以 `UNEXPECTED_EOF_WHILE_READING` 结束；没有执行 GET 或下载。 | 当前根域探测失败只表示本环境没有取得服务响应；不证明 archive 或其 payload 已删除。此线暂时不能提供可核验 manifest/LFN。 |

**诊断结论。** 文献/目录/端点线索 `5` 项，已取得的 task-compatible raw package `0` 项，生产 Wilson-loop 矩阵 `0` 组。元数据层面找到 `N_t=16` 与 `N_t=32` 的候选几何，但候选并未提供可校验的共同 action/边界约定、QCDml/source manifest、原始文件 bytes/checksums、ordered IDs/失败分母，也没有任何按冻结 source convention 重算的 `R={2,3}`、identity/APE/stout 复数 `3×3` matrices。由此不能认定 F 的 transfer-trace、matched geometry/operator/normalization 或 joint coverage 合同成立；也不能把旧 D0–99 开发样本提升为 C calibration。

文字诊断流：`两篇 β=6.0 论文的 16^4 元数据 + DESY 历史 16^3×32 清单 + JLDG 当前目录 + NERSC 根域 HEAD 探测 -> 5 条候选线索 / 0 个可核验原始包 -> C calibration source 未建立、F matched Nt=16/32 矩阵未建立 -> 不运行 loop/spectral estimator -> 保持 NOT_READY/UNCERTIFIED`。下一次 intake 只接收带有授权/许可说明的不可变包：先验证 QCDml/action/geometry/boundary/normalization 与 ordered full IDs、原文件 checksum、updater lineage 和失败分母；然后由固定 kernel 分别生成 C 四角与 F 两个 Nt 臂的矩阵和 simultaneous coverage。若 16/32 是独立配置流，保留各自 IDs 与联合区间，不按行号伪配对。若公开目录不能给出该包，记录具体缺失的 catalog/LFN 或权限项并停止该来源分支；不发送外部请求、不解封本地 sealed split。C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。


### 2026-12-04 理论输入合同：独立 C calibration 与 matched-Nt F bridge

**C lane 独立校准 source。** 增加独立于 D0–99、候选选择与确认样本的 calibration manifest，绑定 source_root_sha256、ensemble/action/geometry/BC、updater/RNG lineage、ordered full-run IDs、four-corner map、stout/kernel、units、cluster weighting/initial law 和 failed-run denominator；不得复用同一 gauge state、seed stream 或结果驱动筛选。独立性与同一 estimand 是两项门：calibration 与确认数据须对应相同四角总体均值向量、同一 action/ensemble/几何/边界、归一化和 kernel；来源不相交本身不保证校准覆盖目标总体。用真正独立 full-run clusters（或适用于实际 updater 的已证定理）构造四个同配置 loop means 的联合正值 confidence box B，联合失覆盖预算 alpha_C=.025。source manifest 须事前列全体计划 cluster IDs 和状态；任何 failed/unreadable cluster 留在原分母，若先验 observable support 可用则以该 cluster 的全支持区间作最坏补全，否则 calibration abstain，禁止只在成功子集上套 Hoeffding。若第 i 个 loop 的 cluster-level observable 事前有界、支持宽度为 w_i 且有 n_i 个 planned iid full-run clusters，可给每个 mean 分配双侧 alpha_i=.00625；Hoeffding 半宽为 `w_i*sqrt(log(2/alpha_i)/(2*n_i)) = w_i*sqrt(log(320)/(2*n_i))`，四个区间以 Bonferroni 合成 B。非等权 cluster 需按实际固定权重重推支持宽度；没有有界支持或真实 cluster 独立性证明时不能调用。冻结 reader 的 Creutz map chi 在正盒 B 上按原公式的单调端点求外包 J=chi(B)。只有 J 完全包含于三个块长的现有 MBB hull、全 hull 过既定 invalid-denominator 门且 half-width <=.02 时才可报告；否则 abstain。其保证是无条件 selective validity：令真实四维均值为 \(\mu\)，若 report 且 \(\chi(\mu)\notin H\)，在 \(J=\chi(B)\subseteq H\) 下必有 \(\mu\notin B\)，故错误报告概率不超过 .025。它不证明 MBB 自身有效，也不保证条件于 release 的覆盖率；独立 source 的 bytes/lineage、定理输入、失败分母及 reviewer 缺一即不产生校准收据。

**C 的快速必要精度预检。** 对冻结四角顺序、符号 `(-,+,+,-)` 和正均值矩形 `B=prod_i[L_i,U_i]`，Creutz log map 的精确矩形像半宽为 `0.5*sum_i log(U_i/L_i)`。若该值已经大于 `.02`，任何包含 `chi(B)` 的校准区间都不能满足冻结 half-width 门，可在跑 MBB 前报告 `ABSTAIN_C_INTERVAL_TOO_WIDE`。若四角用相同相对半宽 `e`（各边为 `mu_i*(1±e)`），必要条件等价于 `e<=tanh(0.005)≈0.0049999583`；这只是规划筛查值，不是经验可行性证据。即使预检通过，仍要以独立校准 source 构造的真实覆盖盒、ordered planned/failed clusters 和同一估计量证明 `chi(B)` 被三个既定 MBB hull 包含。非等权 iid full-run clusters 下，每个角点固定权重 `a_k` 且支持宽度为 `Delta_ik` 时，角点均值的双侧 Hoeffding 半宽为 `sqrt(0.5*log(2/alpha_i)*sum_k a_k^2*Delta_ik^2)`；权重与失败补全规则都须事前冻结。

**F lane matched-Nt 输入和可选热污染界。** 固定同空间体积 16^3、Wilson beta=6、边界/更新器一致，完整 source 按各自有序配置/block IDs，对每个 (Nt=16 或 32, R=2 或 3, t=1..7, block_id) 提交一张复数 3×3 C_ij。两端各以 (identity, APE, stout) 为固定基底，九个矩元随同一 block 联合传播。matched 指 action/coupling/spatial geometry/operator/normalization 相同，不假设 Nt 两臂逐配置相同；若有合法配对须记录映射，否则保留独立 IDs，并对两臂给 joint simultaneous cover，不能按行号伪配对。绑定矩阵元素和拟合窗口，保留每臂 planned/valid/failed/abstained。依照 [q overlap 合同](lane_contract_v2.json)，前向谱残数为 Z_ni conjugate(Z_nj)。在已审阅的正 transfer 表示与端点约定下，对角元给出非负的 |Z_nk|²；非对角残数可以是复数，其实部可以为负，受联合谱矩阵的半正定结构约束。对全矩阵作联合有限 Nt 谱拟合，按各裸算符自己的 overlap ratio 形成 q_k。GEVP 的复合投影用于初始化、标态和敏感度诊断，不能填充裸算符 q 格，也不能补足冻结力估计量的 bridge。拟合继续使用冻结 t0=1, td=2, t=3..7, tmin=3,4,5, 2/3-state 路线。

对同一对角算符，定义未归一化 transfer trace Y_N=Z_N C_N，分解为与 Nt 无关的前向项 Fwd 和 thermal remainder T_N=Y_N-Fwd。仅当审阅证明所有 remainder 项系数非负、(h+x)_N=T_N/G、共同空间谱/端点/归一化成立，且真空激发隙 Delta_v>=Delta_L>0 时，有 T_32<=exp(-16 Delta_L) T_16。标准 Wilson action 的正 transfer-matrix 结构支持考虑此类谱表示；它不单独证明本任务的有限-Nt 分解与估计量桥，必须逐项 review。改良作用量一般不能默认保留谱正性。参见 [Lüscher, DESY 76/54 (1976)](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) 与 [Lüscher–Weisz (1984)](https://www-library.desy.de/preparch/desy/postpr/1984/desy84-018.pdf)。令 D_U 是同一 simultaneous spectral/normalization set 上 Y_16-Y_32 的向外上端点。若 D_U<0，则该 joint set 与正热余项关系矛盾，输出 `ABSTAIN_INCONSISTENT_SPECTRAL_SET`；不得把负上端点裁成零而报告零污染。仅 D_U>=0 且 G_L>0 时，才可用
(h+x)_16 <= D_U / ((1-exp(-16 Delta_L))*G_L)。
其中 Y_16、Y_32、D_U、Delta_L、G_L 的联合外包及相对 partition-function normalization 必须在同一谱 confidence set，相关随机失覆盖计入既定 alpha ledger；未经 rescale 的归一化 loop means 不能直接相减。该式给出 `h+x` 联合上界；在 `h,x>=0` 同一覆盖事件成立时，它也给出各自不超过同一 `S_U`，经 force stencil 传播后 `B_hx/f_L<=1.0%` 即同时满足原 h/x 分项门，且 systematics 总额只计一次 `B_hx`。它不代表从数据中分别识别了 h 与 x，也不替代 stout estimator bridge 或 identity `F_ref` bridge。若谱残项含非正系数或与冻结分解不一致，禁止使用并回到完整 q/h/x fit，缺覆盖则 abstain。

若 source 提供归一化 loop 均值 `C_N=Y_N/Z_N` 而不是绝对 `Y_N`，可用同一个 joint spectrum 中的相对配分函数比 `rho=Z_32/Z_16` 消去未知绝对尺度：令 `D=C_16-rho*C_32`、`G_16=G/Z_16>0`，取 `D_U=sup_joint D`、`G_16,L=inf_joint G_16`，则

```text
(h+x)_16 <= D_U / ((1-exp(-16*Delta_L))*G_16,L).
```

若 `D_U<0`，该谱集与非负热余项不相容，必须弃权；不能裁成零。`rho`、`D_U`、`G_16,L` 和 gap 必须由同一覆盖集给出，不能跨独立拟合点值拼接，也不能用各 Nt 的未配对归一化 means 直接相减。

**到基态力与正尺度的桥。** primary 仍是 F0_stout=U0_stout(3)-U0_stout(2)；对每个 joint-spectrum 可行点同时计算 finite-T proxy p(M) 与冻结 estimator g(M)，外包 g(M)-p(M)∈[a,b]、p(M)-F0∈[c,d]，其系统 bridge 为 [a+c,b+d]；统计的 g(Mhat)-g(M) 另计，不准用有效能量精度替代拟合 bridge。这里 M 必须包含所有实际影响 g 的总体量：相关矩阵元素，以及由同一数据估计的 covariance/weight、regularization/SVD cutoff、GEVP/phase convention、fit-window 与 convergence/success selector 和多解选择规则。若这些对象依赖同一样本，必须把依赖放入同一个 joint set；不能固定样本估计的权阵后把它当作已知常量。正尺度 F_ref 是 identity stencil：同一 matched IDs 上给 L_stat,id 及 identity-specific B_id^+，取 L_id=L_stat,id-B_id^+；需保留 L_id、L_stout 两个来源并按 reader 合同用 f_L=min(L_id,L_stout)>0。v4 的 identity-q-only receipt 不能替代 identity h+x 或完整 identity fit bridge。保持 alpha_F=.025：primary/stat 两个 .00625 和 systematics .0125，已有 28-cell/逐长度失败分母与 5%+5%=10% 误差预算不变；所有新随机覆盖进同一账，不能重复花 alpha。独立 reviewer receipt 绑定 reviewer 身份、source/fit/proof digests、假设清单、未决项和签署决定；reviewer 不参与 calibration/production source 选择或拟合，并独立核对角点与时间移位、相对 Z32/Z16 归一化、joint q/h/x coverage、estimator bridge、identity-specific B_id^+ 与各端点外包。

文本流程：independent C calibration lineage -> four positive loop-mean box -> chi(B) contained in MBB hull + .02 gate；matched Nt=16/32 3x3 package -> reviewed joint q/h/x spectrum (optional positive-trace h+x bound) -> estimator bridge -> identity F_ref lower bound >0 -> frozen 28-cell/alpha and error budget -> independent review -> ground-force decision。该合同可供下一执行者直接实现，不是实测 receipt；当前可见 checkout 无 production package，C/F 继续 NOT_READY/UNCERTIFIED，F=GROUND_STATE_FORCE_UNCERTIFIED、physical_score=null、sealed inputs closed。

### 2026-12-04 过量诊断测试精简

为减少只固定一次探索报告、已停止路线或重复手算的测试代码，PR #6 删除 6 个 Wilson 测试文件：B=40→80 和 block-length sensitivity、已不进入 F gate 的 pointwise spectral profile、已结束的 static-profile warm-start continuation，以及两份仅覆盖旧 synthetic pivot-chart panel generator 的测试。相关 source 与图文历史报告保留；活动 pivot/initializer、joint MBB 基础规则、F-lane q/h/x、`3×3` reader、失败分母、force bridge、source/coverage 门仍有回归。两个块长探索不再作为后续工作项，历史数字只作为描述性记录。此次不运行测试；删除测试不等于物理验证。C finite-`T` Creutz 与 F ground-state force 的 source、校准、谱桥和 reviewer 收据仍缺，双 lane 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

本次再删除 `test_wilson_f_lane_pivot_chart_nt32_hybrid_activation.py`：它只锁定已停止的合成 activation report 的私有 initializer floor、旧二项区间与 CSV 作图，不覆盖当前 chart 选择合同。保留 activation screen 的历史结果、生成脚本及 full-fit 复现脚本；活动 pivot 与 initializer 回归不变。未运行测试。

### 2026-12-04 理论审阅后的 F 预算接缝修正

GPT-6.2-Sol 对本地 `force_summary_reader.py` 与 `evidence_adapter.py` 的静态审阅发现：原一致性条件用 `1e-10*max(1,|stat|)` 作绝对尺度容忍，小物理单位下会接受明显低报。例如 estimate=`1e-12`、interval=`[0.9e-12,1.1e-12]`、`f_L=0.9e-12`、caller stat=`0`；真实半宽为 `0.1e-12`，即 `11.1% f_L`，原校验却允许进入后续预算。现已将一致性改为 `rel_tol=1e-10, abs_tol=0`，reader 同时保留 reported 与 interval-derived 半宽，并令预算使用两者较大值。adapter 的 5%/10% 门使用 endpoint-derived statistical halfwidth 和重算的 systematic/linear totals；joint `h+x` 的 component consistency 也采用纯相对检查。

定向负控已并入现有 `test_wilson_evidence_adapter.py` 的 reader 参数化与 force-gate 回归，没有新增测试文件；该反例只需 CPU 即可复核。本轮选跑 reader v3、reader v4 与 direct force-gate 三类相关用例：**5 passed, 19 deselected**；两处 reader/adapter `py_compile` 与 `git diff --check` 通过。未跑 Wilson 全 suite。该修正不提供真实 `I_stat`、identity `F_ref` bridge、matched `N_t=16/32` matrices、谱正性、coverage、alpha ledger、失败分母或独立 review。文字流：`immutable force-summary bytes -> endpoint-derived outward halfwidth -> source-derived q/h+x force bounds -> recomputed systematic + statistical total -> 5%/10% gates -> independent review`。代码 gate 变得保守不改变 F/C `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 或 sealed-input 状态。


### 2026-12-04 Astra 理论收敛：弱重叠态、partition-ratio 与独立审阅

**可冻结的谱限制。** 对只观测有限个时间片的 `3×3` 矩阵，若允许残数任意小的低能静态态，则可向同一谱矩阵加入 `epsilon*v*v† K_N(E',t)`；其有限时窗元素变化至多 `epsilon*max_{N,t}|K_N(E',t)|*||v||^2`，但最低静态能级可变成 `E'`。因此没有最小 overlap/能隙/谱尾限制时，有限 `N_t` 矩阵不能单独给出有限基态力的充分识别；这针对所声明的宽谱类，不表示实际谱必有此态。F lane 必须把弱态纳入同一 joint feasible set 并对冻结 estimator 与 `F_ref` 取最坏界，或给出与 source/算符一致、由外部证据支持的 overlap/gap/tail 界。若 `inf F_ref<=0`，不得转成相对污染百分比，保持 `GROUND_STATE_FORCE_UNCERTIFIED`。

**配分函数比的可选来源界。** 同一 transfer Hamiltonian 将真空能移为 `E_0=0`，令 `Z_N=Tr exp(-N H)`、`p_{n,16}=exp(-16E_n)/Z_16`，则

```text
rho = Z_32/Z_16 = sum_n p_{n,16} exp(-16 E_n)
rho >= p_0,16
rho <= p_0,16 + (1-p_0,16)*exp(-16*Delta_vac) <= 1.
```

只有独立审阅了共同真空归一化，并有同一 joint coverage set 中的 `p_0,16` 与严格正真空 sector gap `Delta_vac` 下界时，这才可收紧 `rho` 并进入现有 `D=C_16-rho*C_32` 的 thermal/mixed 外包。`Delta_vac` 是真空 sector gap，不能以 static-sector gap 代替；只有 `rho<=1` 通常不足以证明 `h+x` 界。它不提供数值 gap 或 `p_0`，也不替代 matched 数据和谱 reviewer。

**生产验收顺序保持冻结。** C 使用与候选选择/确认分离的 calibration lineage，但必须和目标总体共享同一有限-`T` Creutz estimand、四角、kernel、单位、action 与几何；四个正 loop-mean 盒及其 source/coverage/失败分母通过现有 `.025` alpha、MBB hull containment 与 `.02` precision 门。F 的输入仍为匹配的 `N_t=16/32`、每个 `(R=2,3,t=1..7,block_id)` 一张完整复数 `3×3` 矩阵；合法 block pairing 由显式 ID map 证明，否则两 Nt 保留各自 IDs 并做联合覆盖。`q/h/x` 必须由同一个 joint spectrum/confidence set 同时界定，alpha 仅记一次；再按既有 estimator bridge 将 finite-`T` proxy 误差传播到 `F0_stout`，给 identity `F_ref` 的同时正下界，最后由不参与数据选择/拟合的 reviewer 独立重算矩阵约定、时间/归一化、谱假设、端点、bridge 与 force error budget。任何一个缺项均输出完整分母和 `ABSTAIN`。

**文字诊断：** `independent C calibration lineage -> positive four-loop box + same-estimand coverage -> Creutz hull/precision gate`; `matched Nt=16/32 3x3 matrices -> simultaneous joint q/h/x set (+ optional reviewed rho bound) -> weak-state sensitivity included -> finite-T estimator bridge -> identity F_ref lower bound > 0 -> 5%+5% budget -> independent replay review`。这是已补齐的理论验收路径；当前 checkout 没有相应 production matrix/calibration package，不能从理论不等式造出 `rho`、`Delta_vac`、`F_ref` 或 reviewer receipt。

**轻量测试精简。** 删除 `tests/test_wilson_finite_nt_randomized_stress.py`（重复固定 seed 的合成正谱随机循环和报告/hash smoke；有限 `N_t` 恒等式与 `q/h/x` 包络仍由 `test_wilson_finite_nt_toy.py` 直接检查）及 `tests/test_wilson_f_lane_qhx_covariance_stress.py`（只扫描假设相关矩阵网格、没有 production covariance/fit/coverage；相关几何仍由 `test_wilson_f_lane_qhx_design_identifiability.py` 检查）。对应诊断脚本、图、CSV 和历史结果保留；本轮未运行测试，也不改写历史测试计数。

### 2026-12-04 Boucaud β=6、16⁴ source lead 的定向复核

再核对 [Boucaud et al., arXiv:hep-lat/0506031](https://arxiv.org/abs/hep-lat/0506031)：论文原文支持 quenched SU(3)、Wilson action、`β=6.0`、`16⁴`、1000 configs、热化 10,000 updates 后每 100 sweeps 测量的 metadata；这使其仍是 C 几何/作用量匹配的候选，但不是本任务的 source receipt。对已查 arXiv PDF 文本检索 `available` 与 `URL` 均无命中；[DESY Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html)列出的 β=6 quenched 数据则是 `16³×24`/100 与 `16³×32`/149 等不同条目，没有列出该 `16⁴`/1000 package。当前检索没有得到逐配置 gauge-link bytes、ordered IDs、checksums 或授权 manifest。该有限查询不能证明别处不存在 archive，也不把不同几何条目替代 C source。

文字诊断：`exact 16⁴/β6/quenched metadata -> arXiv article has no visible data URL -> checked shared-lattice catalogue lists different geometries/counts -> raw-link manifest and ordered IDs absent from inspected records -> stop this paper-only source branch pending a package pointer`。不联系作者、不下载其他候选数据、不读取 sealed split；Wilson C/F 的 source 与测量 denominator 不变，继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。
</details>

### 2026-12-04 Astra 合同复核与 C reader 闭环

Astra 只读复核确认 C/F 理论路径已冻结：C calibration 必须与 D0–99、候选选择和确认 lineage 分离，同时对齐同一有限-$T$ Creutz 四角、kernel、几何和单位；F 需要 matched `N_t=16/32` 的完整 `3×3` 矩阵、同一个 joint coverage set 的 `q/h/x`、弱重叠敏感度、finite-$T$ estimator bridge、identity-specific `F_ref>0` 以及独立 reviewer。现有 identity-q-only receipt 不能代替 identity `h+x` 或 full bridge。

本次把 C 的可执行结构合同落到 [`c_lane_lineage.py`](c_lane_lineage.py) 并接入 canonical same-snapshot reader：`dependence_receipt` 绑定 manifest/loop matrix/loop-map hashes 与 calibration snapshot root，核对 calibration 与 D0–99、candidate-selection、confirmation-plan 的配置/run/state/ancestor/RNG IDs 不重叠及共同 target hash；review 身份和 receipt hash 一并列出。成功状态刻意命名为 `LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF`，`independence_proven=false`：hash/JSON 结构不能认证 reviewer 身份或其 inventory 完整性。reader 分母现为 6 个 C 校准输入文件。

另修复 direct C gate 的半宽舍入旁路：半宽现由端点精确有理差计算并向外舍入，再与 `.02` 门比较。反例 `hull=[0.09,0.1300000001]`、summary 半宽 `.02` 不再因 `1e-10` 一致性容差而误过门。

文字流程：`immutable C snapshot -> bind 3 target files + canonical lineage receipt -> disjoint declared IDs/ancestry/RNG + same target -> structural result only -> reviewed coverage/interval gate`；F 仍为 `matched Nt=16/32 3x3 -> joint q/h/x -> weak-state feasible set -> estimator bridge -> identity F_ref lower bound -> 28-cell alpha/error budget -> independent replay review`。本次聚焦 CPU 检查 `3 passed, 22 deselected`；输入均为 synthetic fixture，只验证 reader/拒绝规则，不给真实独立性、覆盖、C 测量或 F 谱证据。下一步只需已授权生产包和真正独立审阅收据；当前 source package 仍缺，C/F 维持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。

### 2026-12-04 Wilson F matched-root runtime check

F evidence adapter 现在要求六个 route-level `SourceByteSnapshot` 都解析到同一个 package root。不同 root 立即返回 `ABSTAIN_WILSON_F_SOURCE_ROOT`，并给出单项 `package_root` 分母；同根时在 source-byte verification 上记录 root-binding 状态，再继续原有 route-by-route digest 与共同 summary/GEVP receipt 核对。显式 `source_root/source_paths` 模式原本就在一个 root 下读取。文字诊断：`six F routes -> one declared package root -> route/source byte hashes -> shared force summary and 3x3 GEVP links -> source-root gate -> draft-only`；root 不同即在矩阵/summary进入 F gate 前弃权。

回归并入现有 `test_wilson_evidence_adapter.py`，构造一个 route 从另一 root 捕获、其余五个仍来自原 root 的负控，确认根绑定失败且 `physical_score=null`。精确端点 halfwidth gate 还要求正常 synthetic fixture 的报告宽度向外覆盖端点差，故将测试默认值改为 `nextafter(0.01,+inf)`；这是 fixture 校正，不是门限放宽。本轮 D11 与 Wilson 两个 task-scoped 测试文件共 **29 passed**；没有运行 Wilson 全 suite。root 相同和 SHA 匹配仍不认证 source owner、package 不可变性、matched `N_t=16/32` 覆盖或 reviewer 独立性。

当前缺少真实 C independent calibration package、F matched `N_t=16/32` 的完整 `3×3` raw matrices、共同 joint-coverage 的 `q/h/x`、finite-`T` 到基态力 estimator bridge、identity `F_ref>0` 与独立 reviewer replay。root guard 只修复跨目录 snapshots 可能混合的问题；以上生产证据均未因此补出，C/F 仍为 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 C coverage-box reader 与 F 数值边界回归

**C 代码已完成的结构检查。** canonical reader 现在从同一 `SourceByteSnapshot` 读取 coverage receipt，验证其 target/manifest/loop bytes/map/review hashes 和四角顺序；按精确有理数盒 `B=[L_i,U_i]` 使用单调端点求

```text
J_lo = log(L_35 L_26 / (U_36 U_25))
J_hi = log(U_35 U_26 / (L_36 L_25))
```

然后把端点向外舍入到 binary64，并要求 `J⊆H`。覆盖概率下界拒绝 `<39/40` 或 `>1`；正值、上界 `<=1`、manifest 全 planned IDs 与 valid IDs 一致也在 reader 中检查。其诊断流为 `same-source mean box B -> exact monotone chi endpoints -> outward float interval J -> compare to paired MBB hull H -> structural result only`。实现的限制明确为：任何 planned configuration failed/abstained 当前都 abstain；不做未有先验支持 receipt 的 worst-case fill。测试在 `test_wilson_evidence_adapter.py` 已覆盖 `J⊄H` 与 `coverage probability >1`。

**当时的 C review 绑定缺口（已由下方后续迭代补上结构检查）。** 这一版 reader 只要求 coverage bytes 带通用 `review_receipt_sha256`，没有绑定 reviewer 实际审阅的 `B`。现已改为无循环 claim digest 和独立 `coverage_review_receipt`；该实现仍不验证 reviewer 身份真实性或真实独立性。`dependence_receipt` 的 IDs/ancestry/RNG disjointness 只核对声明表，状态继续是 `LINEAGE_SCHEMA_COMPLETE_NOT_INDEPENDENCE_PROOF`。生产 calibration bytes、真实独立 cluster 律、同一目标总体和独立 reviewer 仍缺失。

**F 可复核的数值改动与剩余桥。** F 两-sector reader 对 block IDs 用相邻元素比较，避免无符号差分回绕；force-summary 与同 snapshot spectral q 上界核对时移除 `8 ULP` 容差，摘要不可低报任意正 q 上界（现有负控令源 q 上界为 `1e-18`、摘要为 0）。但 reader 仍未从 matched `N_t=16/32` 原始矩阵拟合共同 joint set；q 的拟合支持来自 receipt，h/x/identity `h+x` 与 force interval 仍需 source-bound joint coverage，而 v4 stout `h+x` 不生成 identity bridge。

F 的正参考尺度仍是重要实现边界：当前 summary 读取 `positive_force_scale_lower` caller scalar，并只检查它小于 stout interval lower；这并不能推导 identity reference。下一版必须从同源 identity interval 与 identity contamination bridge 的外向端点算 `L_id = L_stat,id - B_id^+`，再令 `F_ref,L=min(L_id,L_stout,L)`，逐项证明下端严格正；reviewer 在相同 source root 复算。若 identity `h/x` 缺失、bridge 有符号区间不闭合或 `L_id<=0`，就维持 `GROUND_STATE_FORCE_UNCERTIFIED`。冻结 estimator bridge仍需报告共同覆盖事件上 `g(M)-p(M)`、`p(M)-F0`（或直接 `g(M)-F0`）的有符号区间，并把统计区间、模型/舍入界与失覆盖预算放在同一本 ledger 中；不得拿最佳谱拟合点值替代全可行谱集。

本轮精简了两个不稳定/无实质信息的测试断言：历史 F 诊断的 snapshot 仍自检自己的 hash，但不再要求旧 source bytes 永远等于当前活跃源码；D06 数值诊断不再用 PNG 大小阈值替代图像 QA。Wilson 定向命令 `tests/test_wilson_evidence_adapter.py tests/test_wilson_f_lane_two_sector_fit_candidate.py` **41 passed**，包含 q=0 对 `1e-18` 来源上界、coverage probability `>1`、`uint64` block ID 回绕拒收。测试只用 synthetic fixtures；没有建立生产 `B` coverage、独立 reviewer、匹配 `3×3` 数据、联合 `q/h/x`、identity bridge 或正 `F_ref`。TODO 保留，C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 C coverage claim 与独立审阅回链

**已实现的结构绑定。** `coverage_calibration_receipt` 对 canonical claim fields（target、manifest/measurement/map hashes、四角顺序、精确均值盒、覆盖概率、方法与 planned/valid/failed/abstained IDs）计算 `coverage_claim_sha256`，摘要不含自身 digest。新的 `coverage_review_receipt` 单独作为 source role/hash 捕获，并回链该 claim digest、target、method 及由 target/manifest/loop/map/claim 组成的 source-root digest；同时声明 source owner、不同 reviewer、独立审阅状态、审阅范围与 accept decision。reader 拒绝 stale claim、source-root 不符、同一 owner/reviewer、scope/status/decision 不匹配；production summary 必须再次绑定 claim digest 与 review-file hash。该 review scope 限于 target alignment、coverage method、同时四均值盒与 planned-failure accounting；lineage 仍由单独的 dependence receipt/review 声明承载。

**文本诊断：** `immutable snapshot -> canonical coverage claim B + source root -> separately hashed review receipt -> check claim/target/method/scope and distinct claimed roles -> outward J=chi(B) subset MBB hull H -> draft-only; reviewer identity and actual independence remain unauthenticated`。source/reviewer 字段只是文件中的声明；hash matching 和 `independence_attested=true` 不认证签署人、签署来源、校准样本的真实独立性或 coverage theorem。`coverage_authenticated=false` 与 `review_identity_authenticated=false` 保持不变。失败配置当前仍整体弃权，未引入无先验支持的 worst-case fill。

回归合并在现有 `tests/test_wilson_evidence_adapter.py`，增加 stale-claim、stale-source-root 和同身份 reviewer 三个参数化负控；`python -m pytest -q tests/test_wilson_evidence_adapter.py` **30 passed**。这只验证 synthetic bytes 的解析、digest/source-root 回链和 fail-closed 路径。仍须补真实独立 calibration source、总体 estimand 对齐与经验证覆盖方法、reviewer 身份/独立性及 planned failures 的事前支持处理；F lane 的 matched `N_t=16/32` 矩阵、joint `q/h/x`、estimator bridge、正 `F_ref` 和独立 review 也未完成。因此 C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-05 待执行的 C 总体核对与 F 联合谱外包重放

- [ ] **PRODUCTION_INPUT_REQUIRED** C calibration 与确认各交一份事前冻结的 cluster 抽样表，calibration 必须来自独立来源；对每组样本记录 source/parent chain、初始化和随机流，证明其与确认数据的独立性，或给覆盖二者联合依赖的校准定理。ID 不重合、不同 seed 字符串或 MBB 本身不能证明独立。逐表注明抽样单位、目标律、初态/热化、固定权重、状态祖先及 RNG、四角映射和失败分母；校准数据不得用于确认估计量的拟合、选择或事后调参，若共享这些步骤必须纳入同一联合事件。对每个角 i 核对 calibration 加权期望 Σ a_k E[X_ki] 等于确认总体 μ_i。run 等权与 configuration 等权遇到随机 run 长度可能给出不同目标，必须据实际计划证明等式。既有 reader 遇到 failed/abstained configuration 时弃权。独立 reviewer 回溯原始 lineage 和已证明的同时正均值盒，再重算 log 端点、J⊆H 与半宽门。
- [ ] **PRODUCTION_INPUT_REQUIRED** F 的匹配表对每个 Nt=16,32 的各自计划 block、R=2,3、t=1..7 指明九个复矩元的源行、端点算符及复共轭顺序，并记录 action、显式 $\beta$、空间几何、矩阵归一化及跨 Nt 的物理匹配合同。跨 Nt pairing 可选：有事前合法映射时才配对；否则分别构造 $S_{16},S_{32}$，对每个最终谱格 $c$ 预分配 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$，用并集界得到乘积集合的联合覆盖，不要求两来源独立。再与共同的谱/热模型约束集 $\mathcal{M}$ 相交，得 $\Omega=(S_{16}\times S_{32})\cap\mathcal{M}$。每个 Nt 内仍须以真实 block ID 配对 kernels、R、t。逐分支保存正半定残数、弱态/遗漏态上界、归一化、fit/selection 规则及有界的 q/h/x。只具有边际置信区间而未证明联合覆盖时无法放行。匹配只涵盖已证明等价的空间理论和固定算符，不可外推至其他 Nt、格距、R 或 stout 参数。
- [ ] **PRODUCTION_INPUT_REQUIRED** 从匹配的 `N_t=16/32` joint-spectrum 可行集合 $S$，在同一个 simultaneous coverage event/区域内，联合外包两种 kernel、全部四角的 q/h/x、拟合/selector 所需总体量与 model bridge；若 covariance、权矩阵、正则化、奇异值截断、fit-window 或收敛选择由同一样本估计，也纳入该集合。每个共同 circular-block bootstrap draw 先求 $m_b=\min(g_{id,b}^{finiteT},g_{stout,b}^{finiteT})$；按冻结的 block length 2/5/10、每长度 10,000 draws 取单侧 `.00625` 下端并取三者最小值 $L_{pair}$。逐长度保留 planned/valid/failed/abstained；在没有 worst-completion quantile 证书时，每长度 invalid 必须为零，不能删失败 draw 后按成功子样本重算。令 $g_k(\theta)$ 为冻结 fit/selector 得到的有限-$T$ 力，$p_k(\theta)$ 为同源四角谱 proxy，$F_{0,k}=U_{0,k}(3)-U_{0,k}(2)$。joint spectrum 中的 $q/h/x$ 必须联合外向传播并覆盖 $p_k-F_{0,k}$ 的有限-$T$/谱污染；$M_k\ge0$ 仅覆盖未由这些分项计入的 $g_k-p_k$ fit/selector/model residual（含六个 fit branch 的同时 hull 及数据决定的 covariance/权矩阵、SVD、窗口、收敛和选择影响）。因此本冻结分解为 $B_k=\sum_{c=1}^4(q_{kc}+h_{kc}+x_{kc})+M_k$。不得把直接的 $\sup_{\theta\in\Omega}|g_k-F_{0,k}|$ 填入 $M_k$ 后再加 $q/h/x$，否则同一污染会被重复扣除；若只有直接全桥界 $D_k\ge\sup|g_k-F_{0,k}|$，只能把 $D_k$ 单列为替代的 total-bridge 上界，不能称为 fit/proxy model cell，也不替代 28 个 q/h/x/model component 的逐格预算核验。若两条合法全桥都已证明，可把 $D_k$ 与分项和作额外敏感度比较，但 production gate 仍按冻结分项 ledger。统计拟合误差另列，不能由有效能量精度代替。这样才能使用对称修正 `[-B_k,+B_k]`；不能把有符号单侧差当作负预算。对同一 kernel 四角令 $z_c=q_c+h_c+x_c\ge0$，以冻结 stencil 符号 $s_c\in\{-1,1\}$ 取 $|\sum_c s_c\log(1+z_c)|\le\sum_c\log(1+z_c)\le\sum_c z_c$，再加 $M_k$ 得保守 signed correction `[-B_k,+B_k]`。同源外向计算 $L_k=L_{pair}-B_k$、$F_{ref,L}=\min(L_{id},L_{stout})$，并要求严格正。v5 reader/gate 现在实现的是这条 bridge 的声明输入重算；它不从原始矩阵估计 $L_{pair}$，也不证明 draw/coverage 或正谱前提。随后按原 28-cell、5%+5%+10% 预算重算 stout primary。所有未排除谱分支取并集；独立 reviewer 回放 Nt 配对、矩阵来源、热项、q/h/x/model、逐长度失败分母、端点与 alpha 分配。缺任一输入、joint coverage 或可使 $F_{ref,L}\le0$ 的分支时保留 `GROUND_STATE_FORCE_UNCERTIFIED`。

**C 的复核表。** 以 calibration/confirmation 两列对照 root、父状态与随机流、选择数据、群集权重、四角及各自 planned/valid/failed/abstained IDs。逐角列出同一总体均值的覆盖端点，记录最小正端点、单调像 J、三个块长各自的区间和 draw 分母、最终 hull H、J 两端距 H 对应端点的余量及 H 半宽。独立 reviewer 依据 producer 以外可验证的发布记录核查来源及签署身份；重放 containment、.025 总失覆盖账和 .02 半宽。其错误控制是错误且发布的无条件概率，若只在通过 gate 的样本上估计覆盖率，分母与该保证不同。

**F 的 paired-min 覆盖仍需生产证明。** 同时置信事件中若 L_pair≤min(g_id,g_stout)，且对每个 kernel 有 |g_k−F0_k|≤B_k，则逐项 F0_k≥L_pair−B_k。这一步只依赖同一事件内的不等式。两个总体力相等时 min 在交点不可微，即便 10,000 个配对 draws 全有效，percentile 端点的有限样本覆盖仍须另证。一种可复核的充分条件是对同一有限 T estimand 构造覆盖率至少 1−.00625 的联合区域 T，重放 L_pair≤inf_T min(g_id,g_stout)；只在包含关系成立时采用原有 L_pair。此方案只消耗原有 positive-scale 统计预算；T 的依赖定理、权重、失败与选择规则仍须有来源。主力 statistical interval 也须用其自身的覆盖证据。若选择其他证明，须覆盖两力相等、接近相等和实际抽样律。

文本或图按 (Nt,R,t) 展示九矩元覆盖与每臂 blocks 分母，另列 (kernel,corner,q,h,x)、模型桥 sup|g−proxy| 的外包、各块长 L_pair、两条 L_k 和最后的正尺度；主力与正尺度的 draw 分母分别按块长报告。每个无法界定的弱重叠/热分支记录哪一项无界或使下界非正。独立审阅须回到原矩阵、配分函数归一化、覆盖定理与 fit/selection 规则。缺 C 独立校准、匹配谱、有效统计覆盖或其审阅仍保持对应 lane `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 C confirmation-design source binding 与 reversed-interval guard

direct C gate 现在先拒绝 coverage image `J.lower > J.upper`，再验证 `J⊆H`。canonical C reader 新增不含 confirmation measurements 的 `confirmation_design` source role：设计 bytes 固定 action/geometry/BC/kernel/four-corner estimand、configuration-equal stationary mean、事前排除 calibration 数据用于拟合/选择的声明，以及固定的 run-weighting/shared-preprocessing policy。reader 要求其 target contract 与 calibration 一致、lineage 的 `confirmation_plan` 指向同一 design source root；同时将 design SHA 纳入 coverage claim/review source root。reader 输出 `source_independence_authenticated=false`，因此这是一份可核对的抽样设计合同，不是独立性证明或 confirmation 数据。

诊断数据流：`predeclared confirmation design -> match frozen C target law and weights -> bind to lineage plan -> bind digest into coverage review root -> read calibration bytes only -> C interval/containment checks`；direct gate 对倒置 J 直接 `ABSTAIN`。改动复用既有 Wilson 测试文件，全部 C/Creutz 定向回归 **14 passed**，未新建测试文件。

这关闭了目标总体、权重和 confirmation 计划之间原先没有字节级关联的设计接口，也修复倒置区间漏洞；reviewer/样本来源身份仍只是未认证声明，coverage theorem、实际独立 calibration clusters、confirmation 数据及其 failure denominator 仍未提供。Wilson 当前仍只发现 Nt=32 的公开开发候选，没有同目标 law 的独立 Nt=16/32 测量包；C 和 F 的生产门继续 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 F_ref paired-min bridge v5 实现

F 的 source schema 已升级到 `wilson-f-force-summary-input-v5-positive-reference-bridge`，旧 v3/v4 caller-supplied `positive_force_scale_lower` 输入会 fail closed。v5 要求 producer 声明的同源 paired-min statistical LCB、精确 estimand ID、两 kernel 的 q/h/x 四角和 identity/stout model bounds。实现计算每 kernel 的保守 signed bias 区间 `[-B_k,+B_k]`，以精确二进制有理数求和并向外舍入 `L_k=L_pair-B_k`，再取正的 `min(L_id,L_stout)`。force interval 与 positive-scale 两组 MBB draw 均逐长度分母化：receipt 要分别给 `force_interval_draws_L{2,5,10}` 和 `positive_force_scale_draws_L{2,5,10}`，每格计划 10,000；summary 的两份 `invalid_*_draws_by_block_length` 合计须等于总 invalid 数，并逐格匹配失败/弃权分母。v5 只有标量端点，没有 worst-completion quantile 证明，因此每项、每个 block length 的 invalid 数必须为零。reader 与 direct evidence gate 都从同一摘要对应的原始字节严格重解析 caller summary，再按源 corners/model/LCB 重放 reference bridge 和 stout 分项预算；主预算采用 `log1p(z)<=z`、精确 dyadic 求和和无容差的有理数门限比较。lane map 把 estimator、alpha、block lengths 和传播公式纳入 observable hash。

文本流程：`paired same-block identity/stout finite-T force -> per draw min -> block-length 2/5/10 one-sided LCB hull -> same-snapshot q/h/x+model for both kernels -> signed [-B_k,+B_k] -> outward L_k -> F_ref,L=min(L_id,L_stout)>0 -> stout-only 28-cell/error budget -> independent review`。reader 自身仅验证 schema、字节和代数传播；身份/源权威、paired IDs、joint coverage、正 transfer spectrum、匹配 `3×3` 输入与独立 review 均未由此证明。测试精简删除了三项仅覆盖已弃用 v4 joint-h+x operational schema 的 adapter 用例；相应代数 diagnostic 与 `propagate_absolute_force_budget_with_combined_hx` 仍保留给历史 sensitivity 分析。该改动不改变 C/F `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 或 sealed-input 状态。

**F reference 下端的块长核对（v6）。** 输入须列出 `positive_force_scale_statistical_lower_by_block_length`，键恰为 `"2","5","10"`，每值为有限正的 binary64 端点。reader 与 direct gate 取三者最小值，要求与报告的汇总端点严格相等，并用重算值继续传播；缺键、额外键、汇总值不等于最小端点或非正端点均弃权，JSON 重键拒收。诊断列三个端点与最小值。旧 v5 标量源需生产者回到原结果补齐逐长度端点。仍需逐长度的共同配对 draws、冻结 quantile 规则及适用的联合覆盖证明，才能验证每个端点本身。

### 2026-12-05 公开来源核查：未找到可替代的生产输入

检查了 [JLDG 当前公开配置目录](https://www.jldg.org/ildg-data/)：目录列出 7 组公开 ensemble，列出的条目为含动力学夸克数据，没有本任务所需的 quenched (N_f=0)、Wilson plaquette、(16^4)、β=6.0 raw package。另检查了一篇报告该参数下 SU(3) pure-gauge Wilson 测量的[论文](https://www.sciencedirect.com/science/article/pii/S0920563208004787)；其正文报告相关函数曲线，但所检查 PDF 没有数据下载/availability 指引，且该 observable 不是本任务 C 的 calibration cluster 或 F 的 matched (N_t=16/32) 三算符矩阵。它只能证明有参数相近的发表测量，不能代替 raw IDs、链 lineage、loop bytes 或谱矩阵。此搜索范围仅是 JLDG 公共目录和该论文，不宣称外部没有其他档案；当前 C/F 生产输入仍未找到，两个 source TODO 保留。

### 2026-12-05 测试精简：删除 PNG 字节数阈值

从 Wilson 测试中删除 5 个只检查 PNG 大小是否超过固定字节数的断言；这些图已经由 artifact SHA 校验，字节数阈值不验证图像内容。图文报告的生成、存在性和 hash 检查保留；没有删除有限温 Creutz、`3×3` 矩阵、谱/热桥、q/h/x、覆盖或 source-reader 的行为测试。此次仅删无语义的尺寸阈值，不运行全套 Wilson 测试，不代表校准或物理 gate 通过。

### 2026-12-05 Astra 理论输入与余下 intake 字段

**F paired-min 的块长多重性可由单个预选长度控制。** 令同一有限-$T$ estimand 为 $\theta=\min(g_{id},g_{stout})$，最终 reader 输出 $L_{min}=\min_{L\in\{2,5,10\}}L_L$。在观测前固定任意 $L_0\in\{2,5,10\}$；因 $L_{min}\le L_{L_0}$，有
\[
\Pr(L_{min}>\theta)\le \Pr(L_{L_0}>\theta).
\]
因此只要 $L_{L_0}$ 对实际配对总体满足单侧错误率 $\le0.00625$，`min` hull 保留同一保证，不需再对三种 block length 分 alpha。$L_0$ 必须事前固定，且该保证应直接覆盖 $\min(g_{id},g_{stout})$，包含两力相等/近等；这只消除长度选择的额外 Bonferroni，不校准 percentile bootstrap、不证明独立/Markov 抽样，也不证明其他长度本身各自覆盖。现 reader 重算三个报告端点的最小值，但没有 `anchor_L`/覆盖 proof/原始 paired draws，因此只核对代数，仍未验证这个概率前提。

**C calibration source intake（和 confirmation 分根保存）。** 每份 immutable package 应有 `target_contract`（16⁴、Wilson β=6、边界条件、stout 参数、四角和 configuration-equal stationary mean）、`calibration_manifest`（source/parent chain IDs、初始状态、更新器/kernel 与版本 hash、完整 transition clock 含拒绝、保存 stride、ordered configuration IDs、RNG lineage、loop-exporter hash）、`confirmation_design`（事前 sample unit、权重、shared preprocessing/选择数据政策）和 `coverage_calibration_receipt`（校准方法、单侧/双侧端点、alpha=.025、每个独立 calibration cluster 的完整 planned/valid/failed/abstained、invalid-draw 处置、精度半宽 .02、失败原因）。必须证明 calibration cluster 与目标确认总体对齐；若按运行等权而非 configuration 等权，需证明对同一个四角均值目标的识别。不同 ID、随机 seed 标签和 MBB 长度都不证明独立。独立 reviewer 要从原始四 loop means 重算正均值/log/有限-$T$ Creutz 区间 $J$、检查同时盒 $B$ 及 $J\subset H$；D0–99 不得再充作独立 calibration/confirmation。

**F matched-spectrum intake 和 estimator bridge。** 每个已获准的 `N_t=16/32` package 应绑定同一空间 action/几何/β/边界/静态源和 operator convention，另列实际 temporal extent 与 ensemble ID；跨 `N_t` pairing 是可选项：有事前合法映射时提交映射和联合覆盖证明；否则逐格给出同时集合 $S_{16,c},S_{32,c}$ 及 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$，用并集界构造乘积覆盖，不要求跨体积依赖假设或共同 ID。原始 complex `3×3` 矩阵按 `(kernel, config/block, R=2,3, t=1..7, i,j)` 保存九矩元、source/sink 顺序与复共轭规则、dtype/shape/轴序/归一化、byte slice hash 和失败行。以同一覆盖集合 $S$ 对两 kernel、四个 `(R,T)=(2,3)\times(5,6)` corners 联合传播 q/h/x（24 项）及模型项（4 项），固定总 systematic alpha=.0125/28；保留弱重叠、未解析态和热迹分支，不能以最佳拟合点剪枝。对每个 kernel $k$，同一 $S$ 给出有符号 estimator bridge $g_k^{finiteT}-p_k$ 与 $p_k-F_{0,k}$（或直接 $g_k^{finiteT}-F_{0,k}$）的外向区间；已有 q/h/x 已覆盖的偏差不能再塞入 $M_k$ 重扣，$M_k$ 只包含尚未支付的模型/estimator 残差。配对数据上预先固定 $L_0$ 后验证 $L_{L_0}\le\min(g_{id},g_{stout})$ 的 0.00625 覆盖，再令 $B_k=\sum_{4 corners}(q+h+x)+M_k$、$L_k=L_{pair}-B_k$、$F_{ref,L}=\min_k L_k$，并要求 $F_{ref,L}>0$。独立复核应从原始矩阵重建 $S$、重算热权重/四角传播、逐项核查 alpha 与 overlap/尾项，确认没有双重扣除。

文字流程：`独立 C calibration package -> chain/source/design/weights -> 四角正均值盒 -> outward chi interval J -> compare calibrated H and .02 precision`；`matched Nt=16/32 raw 3x3 -> optional paired coverage OR per-Nt S16×S32 with alpha16,c+alpha32,c<=.0125/28 -> common spectral/thermal set Ω -> joint q/h/x + model residual -> preselected-L0 paired-min lower bound -> signed estimator bridge -> positive F_ref,L -> stout force budget -> independent replay`。Astra 给出的结构字段与不等式是研究合同，不是生产 receipt。本轮没有得到 C calibration IDs、F matched matrices、联合覆盖、bridge bounds 或 reviewer 签署；所以不勾选现有 C/F open items，保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。继续的 agent 应先做获准 package intake/replay 和对应的表/图文分母；若 package 未提供，只报告 `planned/valid/failed/abstained=...` 缺项行与弃权理由，不生成 toy 代替生产结果。

### 2026-12-05 Astra 独立复核：C/F 生产合同核对表

未发现需要由当前实现自行猜定的物理常数；尚缺的量应从 producer 原始 package 重算。C lane 的下一输入是一份与 D0–99、开发/选择/确认分根的 calibration root，附目标合同、链 lineage（包含拒绝更新的 transition clock）、完整 ordered IDs、权重/共享 preprocessing policy、每个独立 cluster 的覆盖校准及精度预算。reviewer 从原始四个正 loop means 重算 log-Creutz 的 `J`，并复核联合正盒 `B`、`J⊆H`、`alpha_C=.025` 和半宽 `≤.02`；ID 不同、seed 不同或 MBB block length 不同都不能单独证明独立。

F lane 的 producer package 必须匹配 action、空间几何、β、边界、static source/operator convention，并同时含 `N_t=16,32` 的原始 complex `3×3` 矩阵、轴序/归一化/共轭约定、byte/slice hashes 和全失败分母。对两 kernel、四个 `(R,T)` corners 在同一个覆盖集合 `S` 上同时给出 `q/h/x` 与模型残差界；用有符号区间桥接 `g_finiteT → p_stencil → F_ground`，让 `M_k` 只覆盖尚未由 `q/h/x` 支付的残差，避免重复扣预算。统计端预先固定 `L0∈{2,5,10}`，交付对 `min(g_id,g_stout)` 的单侧 `.00625` 下界覆盖证明。v6 reader 实际使用 `L_pair=min(L_2,L_5,L_10)`。因为 `L_pair≤L_L0`，`P(L_pair>min(g_id,g_stout))≤P(L_L0>min(g_id,g_stout))≤.00625`，无需假设这些块长相互独立。重放表应列三个下端点、预先指定的 L0 和有证明的误判概率，并检查汇总严格等于三者最小值；逐 kernel 得 `L_k=L_pair−B_k`，要求 `F_ref,L=min_k L_k>0`。reviewer 必须独立从原始矩阵重建 `S`、热态权重、四角传播、错误预算和弱 overlap/未解析态覆盖。

下一张诊断表固定列为 `lane | planned | valid | failed | abstained | source root/lineage | coverage theorem+alpha | estimator/bridge interval | positive denominator | reviewer`；F 的配套图按 kernel 画 `L_pair`、各项 `q/h/x/M` 扣减、`L_k` 与零线。当前没有 C calibration IDs、matched F matrices、联合覆盖/bridge 端点或独立 review；图只能标 `NOT_COMPUTED`，不得以公开曲线、toy spectrum 或 hash-valid summary 填数。状态保持 `C/F=NOT_READY/UNCERTIFIED`、`F=GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**本轮测试精简。** 删除 `test_wilson_f_lane_transfer_trace_reader.py::test_transfer_trace_report_hashes_match_retained_snapshots`：它只重哈希冻结历史目录 `f_lane_transfer_trace_reader_cpu_20261126_v1`，没有调用现 reader；保留当前 snapshot reader 对 schema/谱/overlap 输入的成功与拒绝测试，以及活动状态报告的 coverage/denominator 测试。图和历史 artifacts 保留作人工审计材料。与 Optimize 读入器合计的定向回归 **20 passed**，`git diff --check` 通过；生产 C/F 数据未运行。

### 2026-12-05 F v7 逐半径 estimator bridge 接线

将 summary bridge 改为按 `(kernel,R,fit_variant)` 输入 `u_fit-p_R` 的精确有理数区间。每个选定 kernel 在 R=2、R=3 各有 6 个 GEVP fit variants；reader 检查 12 个唯一 branch IDs、每个半径恰 6 行，并和 captured GEVP `variant_id -> R` 映射逐一核对。每个 `(kernel,R)` 先取同时区间 hull，再计算 `I_3-I_2=[l_3-u_2,u_3-l_2]`；`M_k` 为此区间最大绝对端点的 outward binary64 上界。producer 的 model bound 若小于该值即拒绝。这样按每个半径分别覆盖，保守涵盖最多 36 个 `R3 × R2` branch pairs/kernel；它们不是 12 个同半径“力拟合”。q/h/x 仍负责同一覆盖域内 `p-F0`，不把该部分重复放入 `M_k`。

source roles 现在拆开专属 `estimator_bridge_review_receipt` 与共享 lane-level `review_receipt`，并要求 source-map 捕获 manifest、GEVP fit-support、matched-matrix receipt、Nt=16/32 两份 matrix bytes 和专属 review。reader 核验来源哈希、`R=2,3`、`t=1..7`、3 个 bare operator 顺序、3×3 矩阵轴声明和 receipt 的交叉哈希；review claim 绑定所有分支、两端区间、每 cell `alpha=1/2240`。输出状态是 `SOURCE_BOUND_REPLAYED_REVIEW_CLAIM_NOT_AUTHENTICATED`，**不是**物理/coverage 认证：raw NPZ 已解码并只校验 schema、ID、轴、形状及有限矩元，尚未从真实矩阵拟合谱或验证覆盖。receipt/source-role 声明和 reviewer identity 仍未认证；实际 simultaneous coverage、谱正性、完整 raw-root 来源和 `F_ref,L>0` 仍由生产输入与独立 reviewer 证明。

合成文字流程：`manifest + q fit support + Nt16/Nt32 matrix byte roles -> matched 3x3 receipt -> two kernels × two radii × six fit residuals -> per-radius hull -> R3-R2 interval -> scoped review -> q/h/x + paired-min force gates`。合成 adapter fixture 的 source-role 分母 `6/6/0/0`、fit-support `36/36/0/0`、selected residual branch rows `24/24`；它的“矩阵 bytes”是占位文字而非真实矩阵，所以不报告为数据覆盖或物理结果。增加 R-label 错配拒绝与 model-bound 低报断言；没有新增测试文件。定向结果：`test_wilson_evidence_adapter.py` **32 passed**、`test_wilson_spectral_q_bound_reader.py` **12 passed**、`test_wilson_lane_contract.py` **18 passed**、Optimize learned-smear test **5 passed**；`py_compile`、`git diff --check` 通过。未运行 PR #6 全套测试，C/F 生产状态不变。

### 2026-12-05 匹配矩阵来源头、int64 顺序和测试精简

Raw matrix NPZ 升至 v2，在矩阵数组旁内嵌 `temporal_extent`、`ensemble_id` 以及空间几何、gauge action、边界、operator basis、source/sink convention；matched receipt 升至 v3，reader 要求两个 NPZ 的这些字段逐一与各自 Nt 和共同 setup 声明相等。它能拒绝 N_t 或 setup 的意外错绑，但这些 header 仍由 producer 声明；外部 source authority 和从原始矩阵重拟合仍是独立门。旧 v1 archive 有意不接受，避免无自描述来源被标成生产输入。

configuration ID 检查改为 `ids[1:] <= ids[:-1]`，避免 `np.diff(int64)` 在全幅边界溢出；一个参数化回归覆盖 `[INT64_MAX, INT64_MIN]` 拒绝、`[INT64_MIN, INT64_MAX]` 接受、重复 ID 拒绝和把 Nt=16 bytes 错标为 Nt=32 的拒绝。另从 Creutz refinement 测试删去精确搜索组合数、最终方向数和轮数断言；保留外包包含、收紧、容差状态、可行性及哈希检查，并把三处重复 artifact-hash 循环收为一个 helper。物理输出与 source-reader 行为测试保留。

文字诊断：`captured receipt v3 -> embedded Nt/ensemble/setup -> raw axes/IDs/finite 3x3 arrays -> fit support and per-radius branches -> source-bound bridge arithmetic -> production coverage/reviewer still pending`。这只证明输入内部标签一致与 CPU 分支算术，不证明标签真实或 `N_t=16/32` 来自声明的 ensembles。定向验收：`test_wilson_evidence_adapter.py` **35 passed**，`test_wilson_creutz_ground_state_bridge.py` **22 passed**，`test_wilson_lane_contract.py` 与 `test_wilson_spectral_q_bound_reader.py` 合计 **30 passed**。C calibration source、F 两个真实 matrix package、统一覆盖集合、q/h/x 和 estimator bridge、正 `F_ref,L`、独立 reviewer 仍未提供；保持 `C/F=NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 F 谱尾 q upper 的正值向外舍入

审阅 `_q_upper` 时发现旧 `log/exp` 路径对正项 `exp(-1000)` 返回 binary64 `0`，而 `exp(-5)` 的结果也会比真值略低；下游却把它作为 source spectral q 的上界。现将每个 stored binary64 ratio/gap 精确解码为 dyadic `Fraction`，以向下的 Decimal exponent lower bound 求正指数；官方 Decimal `exp` 的最近舍入值再取 `next_plus`，逐项乘法与求和向上舍入，最后作 binary64 outward conversion。若指数至少 4096，利用有限 binary64 ratio 的最大幅值给每个正项一个最小正次正规数上界，避免 Decimal 或 float 下溢把它归零；只有输入 ratio 本身精确为零时返回 0。输入长度、时间 extent、有限非负性及结果溢出都 fail-closed。

同一 `tests/test_wilson_spectral_q_bound_reader.py` 加一个双负控：常规 `exp(-5)` 的返回端点不得低于 Decimal 真值；`exp(-1000)` 必须严格为正且仍是上界。和 Optimize 数值 reader 一起定向回归 **20 passed**（Wilson reader 13，Optimize D06 error reader 7），`py_compile` 与 `git diff --check` 通过；未运行全套 Wilson 测试。图文流程：`finite fit ratios/gaps -> exact stored-value exponent -> Decimal exp upper -> outward product/sum -> positive finite q endpoint or ABSTAIN`。该修复只认证输入上界的算术传播，不认证 GEVP fit、正谱假设、生产覆盖或 q/h/x 联合事件；C/F 生产状态继续 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 Astra 补充：C lane 放行事件与 F lane 联合力桥

**C 的概率语义。** 若独立校准样本给正均值盒 $B$ 的保证是 $\Pr(\mu\notin B)\le .025$，并把实际放行事件定义为 $A=\{J=\chi(B)\subseteq H,\ \mathrm{halfwidth}(H)\le .02,\ldots\}$，则逐样本有 `A 且 χ(μ)∉H` 蕴含 `μ∉B`，从而 $\Pr(A\cap\{\chi(\mu)\notin H\})\le .025$。这是无条件错误放行概率的界；一般不能改写成条件覆盖 $\Pr(\chi(\mu)\in H\mid A)\ge.975$。一次 calibration 样本观察到 $J\subseteq H$ 也不能证明未来独立 confirmation 产生的随机 $H$ 会覆盖 $J$；要么对 confirmation 的随机 $H$ 重做该包含检查，要么给出对事前固定的整条 procedure（包括精度/放行规则）的覆盖定理。C reader 应继续输出条件/放行事件，不把此推导包装成未来确认集的覆盖率。

**C source 的最小独立性材料。** 分别 pin calibration 与 confirmation roots，列 source/parent chain、包含拒绝更新的 transition clock、ordered IDs、同目标总体/配置等权、loop exporter 和共同 preprocessing。若共享选择/调参数据，覆盖定理须包含该共享步骤；不同 seed、文件 hash、MBB 长度不是独立性证明。独立 reviewer 从 raw 四角正均值重算 $J$、$B$、$H$、半宽和条件放行率，并确认 calibration procedure 的覆盖证明适用于目标的 configuration-equal mean。缺任一原始源/独立 review 时 C 仍 `NOT_READY`。

**F 的联合有限-T 到基态力界。** 在一个同时覆盖的联合可行集合 $\Omega$ 上，对每个 kernel $k$ 令 $g_k$ 为有限-$T$ force fit，$p_k$ 为由四角有限-$T$ potential 得到的 proxy，$F_{0,k}$ 为冻结定义下的基态静态力。逐 $R$ 的 estimator-fit residual bridge 覆盖 $g_k-p_k$，matched $N_t=16/32$ 的正谱/热态 `q/h/x` 和模型 remainder 覆盖 $p_k-F_{0,k}$；因此可取
\[
B_k^+=\sup_{\Omega}\{(g_k-p_k)+(p_k-F_{0,k})\},\qquad
F_{0,k}\ge L_{pair}-B_k^+.
\]
`M_k` 只含前一项尚未由 `q/h/x` 支付的估计器残差，不能重复扣热谱余量。若事前指定一个 $L_0\in\{2,5,10\}$，并证明它对配对 estimand $\theta=\min(g_{id},g_{stout})$ 的单侧下界误差不超过 `.00625`，由于 $L_{pair}=\min(L_2,L_5,L_{10})\le L_{L_0}$，该最小 hull 也保持同一单侧覆盖，不需假设三个 block length 互相独立。最后须有 $F_{ref,L}=\min_k(L_{pair}-B_k^+)>0$，才可形成两 kernel 的共同正参考力下界。要把 identity/stout 两结果等同于同一物理静态力，还需独立证明两者共享空间 transfer Hamiltonian 且目标基态可识别；单有相同半径标签或谱矩阵尺寸不够。

**生产数据仍是不可代填的输入。** 每个 matched package 应绑定相同 gauge action/β/空间几何/边界/source-sink 与 operator basis，并提供 `N_t=16,32` 原始复 `3×3` 矩阵、configuration/trajectory IDs、矩阵轴/归一化/共轭约定、逐 slice hash 和所有 fit 的 planned/valid/failed/abstained 分母。联合谱审阅须在同一 $\Omega$ 上同时覆盖两个 kernel、四个 $(R,T)$ corners 的 q/h/x 及模型项、弱重叠和未解析谱尾；有限温拟合到 stencil proxy 再到基态力的 bridge 要列有符号区间及逐分项预算。结构 reader 只校验包内标签，不产生原始谱或覆盖率；独立 reviewer 必须从矩阵 bytes 重建 transfer trace、各分支 hull、`L_pair` 和 `F_ref,L`。

文字诊断固定为两行而不生成 synthetic production 图：

```text
C: raw four positive means -> simultaneous box B [coverage .975] -> J=χ(B)
   -> random H / width gate -> release event A -> P(A and miss) <= .025
   [conditional coverage | A: NOT CLAIMED]
F: matched Nt16/Nt32 3x3 bytes -> common Ω and q/h/x/model boxes
   -> per-R six fit-minus-proxy branches -> I3-I2 signed bridge M_k
   -> paired-min L_pair -> L_k=L_pair-B_k -> min_k L_k > 0 -> independent review
```

表格诊断列 `lane | source root/lineage | target weighting | planned/valid/failed/abstained | coverage theorem+alpha | B/J/H or Ω | estimator bridge | q/h/x/model components | L_pair | F_ref,L | reviewer`。本机无 C calibration roots、matched F matrix bytes、原始配对 draws 与独立 reviewer，图表对应栏均写 `NOT_COMPUTED`，不能填旧 D0–99、toy spectra 或历史合成图值；状态仍 `C/F=NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

**测试精简记录。** 删除两个只重读固定日期报告并重复校验 artifact SHA/历史计数的函数：`test_producer_reader_integration_report_hashes_and_counts` 与 `test_transition_chart_status_report_hashes_and_denominators`。它们不调用当前 reader；保留当前 producer/transfer-trace snapshot 测试中的有效输入、错误谱/矩阵、覆盖分母、hash 错绑与 closed-split 行为。报告 artifacts 继续留在仓库供人工追溯，不再由重复测试硬编码其历史状态。

**删除后的定向回归。** 与 Optimize D06 数值 reader 合并运行 `test_wilson_f_lane_two_sector_fit_candidate.py`、`test_wilson_f_lane_transfer_trace_reader.py`、`test_wilson_spectral_q_bound_reader.py` 和 `test_optimize_d06_numeric_error_bound.py`，结果 **45 passed**；`py_compile` 与 `git diff --check` 通过。仅 CPU/结构测试，未读取生产谱/校准包或运行 GPU/MPI。

### 2026-12-05 Wilson 理论输入收敛与轻量测试审计

**C finite-$T$ Creutz lane。** 独立 calibration root 必须来自与 confirmation 相同目标总体、定义和权重，但不能复用 confirmation 的结果选择或调参。若独立 calibration 给四角均值同时盒 $B$ 的覆盖率下界为 `.975`，令 $J=\chi(B)$，实际放行事件 $A$ 要求 $J\subseteq H$、`halfwidth(H)≤.02`、正均值和有效分母。逐样本有 $A\cap\{\chi(\mu)\notin H\}\subseteq\{\mu\notin B\}$，故
\[
\Pr\{A\text{ 且漏掉真实 Creutz 值}\}\le .025.
\]
这是无条件 false-release bound；不能换写成 $\Pr(\chi(\mu)\in H\mid A)\ge.975$，也不推出未来随机 confirmation hull 自动包含当前 calibration hull。独审要从 calibration raw four-corner means 重算 target weighting、$B,J,H$ 和放行规则。C lane 仍选有限-$T$ Creutz primary；同一 calibration 数据上选出的更窄方法不能冒充独立 confirmation。

**F ground-state force lane。** 同一 source/coverage 集 $\Omega$ 必须包含 matched `N_t=16/32` 原始复 `3×3` 矩阵、合法跨 $N_t$ 配对映射或逐格 alpha 并集界的乘积集、两 kernel × 四角的 $q/h/x$（24 个分量）和四个模型格。先为每个 `(kernel,R)` 对六条 fit branch 的 $g-p$ 有符号区间取 hull $I_{kR}$，再取
\[
M_k=I_{k3}-I_{k2}
=[l_{k3}-u_{k2},\ u_{k3}-l_{k2}].
\]
在同一个 $\Omega$ 上，前一 estimator bridge 与 $q/h/x$、model remainder 的 $p-F_{0,k}$ 合并成 $B_k^+$；已在 $q/h/x$ 计过的热/弱态项不得重复放入 $M_k$。若预先冻结某一 block length $L_0\in\{2,5,10\}$ 的 paired-min 单侧误差界为 `.00625`，则 `L_pair=min(L_2,L_5,L_10)≤L_L0` 更保守，保留该覆盖率无需假定不同 block-length hull 独立。最终
\[
L_k=L_{pair}-B_k^+,\qquad F_{ref,L}=\min_k L_k>0
\]
才给出可作归一化的正参考力下界。

可作辅助物理一致性检查的谱 witness：对热污染已经去除/外包的固定投影
\[
c_R(t)=\sum_n w_n z_n^t,\quad w_n\ge0,\quad z_0=\max_n z_n,
\]
若独立来源给某个 $t_0$ 的基态贡献 fraction $\omega_R>0$，则对 $d>0$ 的矩比 $r=c_R(t_0+d)/c_R(t_0)$ 有
\[
\omega_R z_0^d\le r\le z_0^d.
\]
因此 $r_L^{1/d}\le z_0\le \min[1,(r_U/\omega_R)^{1/d}]$（仅当能量非负已证时可使用上端的 1 截断），外向传播 $E_0=-\log z_0$ 可校验弱 overlap / ground-state bridge。有限时间矩阵自身不能给出 $\omega_R$；该 witness 不能代替 joint estimator bridge 或 `q/h/x` coverage。若不同 kernel 要识别为同一物理基态力，还需独立确认它们共享空间 transfer Hamiltonian 与算符目标。

**文本诊断。** `C: independent calibration lineage -> four positive means -> simultaneous B(.975) -> J=chi(B) -> random H/precision gate -> release A; unconditional P(A and miss)≤.025, conditional coverage NOT CLAIMED`。`F: matched Nt16/Nt32 matrices -> one Ω -> six fit−proxy branches per (k,R) -> M_k -> q/h/x + model -> L_pair -> positive F_ref,L -> independent review`。空包分母必须写 `NOT_COMPUTED`，不能把 toy matrix、历史图或 reviewer 的身份自述转换成生产输入。

**本次测试代码精简。** 把 `test_wilson_f_lane_omitted_coverage_source_manifest.py` 三条 transitive source-role 映射检查并入 `test_wilson_f_lane_multistratum_screen.py`，删除仅作字典路径比较的独立测试文件；映射告警保留。Pion/Optimize 的重复输出目录名或固定 snapshot 名断言也已删减，数值、coverage、overflow、矩阵错绑和真实 reader 拒绝行为未删。

### 2026-12-05 public Wilson source 再核对

本地 `data/` 当前只有 `Q0.pt`、`Q2.pt`、`Q8.pt` 三个 convenience files，每个 75,498,627 bytes，hash 由既有 `public_selected_config_audit_20261201_v1/protocol.json` 固定。其上游 [Zenodo record 17494830](https://zenodo.org/records/17494830) 明确称该包是“selected configurations”且为 machine-learning purposes，描述 `16^3×32`、quenched Wilson plaquette `beta=6.0` 和 HMC 参数；[LATTICE2025 README](https://github.com/simon-pfahler/LATTICE2025) 也说明其复现实例挑选了拓扑荷 `Q=0,2,4,8` 的配置。故这些文件可支撑受限的 parser/单配置开发诊断，不构成有序、代表性的独立 C calibration chain，也没有 `N_t=16` 配对包、共同谱矩阵或 per-configuration confirmation denominator。此次只复核本地文件清单/hash 与公开 metadata，没有下载 755 MB archive 或执行物理测量。

文字数据流：`three selected Nt=32 configs -> source bytes available for smoke diagnostics -> no independent C calibration lineage / no matched Nt=16 matrices -> no simultaneous Ω or positive F_ref,L -> C/F producer gates stay NOT_COMPUTED / ABSTAIN`。C 仍为有限-$T$ Creutz；F 仍为独立的基态静态力；两 lane 的独立 review、`NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null` 与 sealed-input boundary 均不变。

## 2026-12-05 公共 Wilson 数据目录线索（仅元数据检索）

本轮检索到两条值得后续联系数据维护者的历史来源，但它们都不是已取得的生产输入。DESY 的 [Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html) 明确说明这是“曾在组间共享”的目录，数据“可能仍可用、请联系下列人员”；其中列有 quenched `16^3×24, β=6.0, 100 configs` 和 `16^3×32, β=6.0, 149 configs`，没有 `16^3×16` 配对项。它可以作为获取 `Nt=32` 或源信息的 lead，不能据此推断文件仍可下载、两集合存在共同 trajectory IDs，或可建立本任务 C calibration。

Wissel et al., PoS(LAT2005)164 的 [高温研究 PDF](https://citeseerx.ist.psu.edu/document?doi=154a0760d6b454c5ef4f04cc472dc851ac76b2fe&repid=rep1&type=pdf#page=2) 在 simulation-details 表中列出 quenched Wilson-plaquette 热组态；例如 $T/T_c\simeq1.49$ 一行有 `β=6.872, N_t=16, N_s=64/48/32`，并报告相应配置数。它提供了 `Nt=16` 的文献来源线索，但表中没有同一 `β, N_s` 的 `Nt=32` 配对样本清单，也没有本项目所需逐 configuration 的复 `3×3` potential matrix bytes、轨迹时钟、四角 Creutz loops 或谱/q/h/x 包。因此不能与本机挑选的 `16^3×32` convenience configs 拼成 matched package；物理参数及组态身份不一致也不能靠重采样修复。

文字状态图：`公开元数据 lead: quenched β6.0 Nt24/Nt32 + high-T Nt16 ensembles -> no access/lineage or matched Nt16/Nt32 raw matrix pair -> C independent calibration and F joint Ω remain NOT_COMPUTED -> next admissible work: data-owner contact/intake manifest, then verify action/β/Ns/Nt/IDs/matrix convention before any analysis`。这是定向网页元数据检索，不是对所有公共 archive 的穷尽审计；本轮未下载组态、未读 sealed data、未测 Wilson loops。C/F 三个 production TODO 保持未勾选。

## 2026-12-05 C/F 先验可行性诊断

**C lane 必要条件。** 冻结的 primary 是 stout 下 $(R,T)=(2,5)$ 的绝对有限-$T$ Creutz 比，
\[
\chi=-[\log\bar W(3,6)+\log\bar W(2,5)-\log\bar W(3,5)-\log\bar W(2,6)].
\]
对四个正 loop-mean 的矩形同时盒 $B=\prod_{i=1}^4[l_i,u_i]$，其精确 log-stencil 像 $J=\chi(B)$ 的宽度是 $w(J)=\sum_i\log(u_i/l_i)$。若放行要求 $J\subseteq H$ 且 $\mathrm{halfwidth}(H)\le0.02$，必有 $\sum_i\log(u_i/l_i)\le0.04$；若四角拥有相同相对半宽 $r$，则 $4\log[(1+r)/(1-r)]\le0.04$，即 $r\le\tanh(0.005)\simeq0.0050$。还需核对中心偏移：$|\mathrm{mid}(J)-\mathrm{mid}(H)|+\mathrm{halfwidth}(J)\le\mathrm{halfwidth}(H)$。这是矩形盒方案的必要精度筛查，不是覆盖证明；非矩形联合置信集应直接传播，不能套用矩形宽度公式。诊断表列四角 $\log(u_i/l_i)$、总宽、中心偏移及 `.02` 门。

**F lane 正参考尺度检查。** primary 仍为 stout 基态离散静态力 $a_sa_tF_0=U_{0,stout}(3)-U_{0,stout}(2)$，$R_{mid}=2.5$。在共同 $(N_t=16,32)$ 谱覆盖和 paired-min 事件上，若 $L_k=L_{pair}-B_k^+$，则
\[
F_{ref,L}=\min_{k\in\{identity,stout\}}L_k=L_{pair}-\max_k B_k^+>0
\]
是正参考尺度的充要算术条件；其中 $B_k^+$ 必须来自同一覆盖集合下的 fit-to-proxy bridge、24 个 $q/h/x$ 分量和 4 个 model cells，不能重复扣同一热/弱态污染。诊断表列 `L_pair | B_identity^+ | B_stout^+ | L_identity | L_stout | F_ref,L` 并画零线。该不等式只检查给定端点是否可能放行；真实 joint coverage、匹配复 $3×3$ 矩阵和独立 review 仍未提供，故所有生产端点保持 `NOT_COMPUTED`。

文字流程：`C four positive means -> log-width + center-offset preflight -> independent .975 calibration and release rule`；`F matched Nt16/Nt32 matrices -> one joint Ω for q/h/x and model cells -> paired-min LCB -> signed estimator bridge -> F_ref,L>0 -> independent replay`。本节只增加代数必要条件，不把 metadata lead、toy fixture 或历史图当作生产收据。

### 2026-12-05 更贴近目标参数的公开数据线索

Doi et al. 的 [有限温格点研究](https://arxiv.org/abs/hep-lat/0402005) 报告标准 Wilson gauge action、quenched、$\beta=6.0$，并使用 $16^3\times N_t$ 且包含 $N_t=16$；这是与 C lane 的 $16^4$ 完全相同的几何，也可作为 F 的 Nt16 参数候选。论文说明每个格子生成 100 组态、热化 1000 sweeps 后每 500 sweeps 保存一次；但论文所报告的是凝聚算符测量，没有给可下载的原始 gauge bytes、配置/transition IDs、含拒绝步的完整时钟、RNG lineage、C lane 四角 loop bytes 或 F 的复 $3\times3$ 谱矩阵。本次定向搜索没有找到该组态的直接公开 package。因此它是值得核对作者/归档的精确参数线索，尚非 calibration 或谱输入收据。

DESY 的 [历史 Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html)另列 quenched $16^3\times32,\beta=6.0$ 的 149 个 Kogut et al. 组态，并注明数据“可能可用、需联系维护者”。清单没有证明其 action/source 与上述 $16^4$ ensemble 一致，也没有列原始文件、ordered IDs 或三算符矩阵；两份不同 $N_t$ 清单不能按行号组成配对样本。若维护者能提供两个完整 package，可在匹配 action、空间几何、边界和算符后，分别构造两个覆盖集合并按逐格 alpha 并集界控制，不要求共享 ID 或跨体积独立性。

**2026-12-05 再检索到的 Nt16 原始源线索。** [Ueda et al. 的 Wilson-loop 矩阵研究](https://pos.sissa.it/171/046/pdf) 报告 quenched、各向同性 plaquette/Wilson gauge action、$\beta=6.0$、周期 $16^4$、100 个配置，并用 APE smearing 次数 0/8/16/24 的四个 $Q\bar Q$ 基底构造 $W_T^{jk}$。它是 C lane $16^4$ 独立校准和 F lane $N_t=16$ 的高特异性数据拥有方线索；但论文没有提供本任务可直接验收的逐配置矩阵 bytes、ordered IDs、chain clock/RNG lineage 或独立覆盖包。论文的矩阵是四态基底，不能静默当成任务所需的 $3\times3$ 矩阵；若取得数据，必须预注册并复核三态截断和与 $N_t=32$ arm 一致的算符/归一化。[Boucaud et al.](https://arxiv.org/pdf/hep-lat/0506031#page=9) 另报告 quenched Wilson $16^4,\beta=6.0$ 的 1000 配置模拟，热化 10000 updates、$16^4$ 每 100 sweeps 取样；该文测 Landau-gauge ghost propagator，没有给 Wilson-loop 矩阵包或本任务 ordered IDs，因此目前只算潜在 gauge-source/data-owner lead，若能取得原始 link bytes 才能重算目标 loops。JLDG 当前 [dataset landing page](https://www.jldg.org/ildg-data/index.html) 自报列有七组合作数据集，页面所列描述没有匹配的 quenched Wilson $\beta=6.0$ source；页面说明可从 QCDml/ILDG metadata 取得 ensemble/LFN，实际配置访问遵循 ILDG/JLDG VO 流程。该目录快照不证明其他站点不存在所需数据，也不构成生产文件访问。

文字诊断：`Doi Nt16 metadata + Ueda 16^4 four-state Wilson-matrix source lead + Boucaud 16^4 gauge-source lead -> request raw per-config bytes/IDs/lineage -> DESY/OSU Nt32 lead -> verify common action/setup/basis -> build C calibration or F Nt16/32 package`。当前仍没有可读取的原始矩阵/组态包、完整 ordered IDs、覆盖证明或 reviewer bytes；不得把论文表格/图、100/1000/149 计数或参数匹配当作配置身份与 paired data。C calibration 和 F joint $\Omega$ 的所有生产端点仍 `NOT_COMPUTED`，状态保持 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。


### 2026-12-05 移除重复 PNG 文件头断言

本轮从六处报告 smoke test 中移除仅检查 PNG 固定 magic bytes 的断言；同一测试仍遍历 artifact manifest 并对图像实际字节重算 SHA-256，同时保留报告状态、分母和物理弃权行为断言。此前已删的 PNG 固定字节数阈值继续保持删除。没有删数值边界、矩阵/谱输入、分母守恒、拒绝路径或 source-root/hash 行为检查；没有新增测试，也未运行测试套件。

Astra 的 AST 对照没有发现可证明重复或被遮蔽的测试函数；不再按 `diagnostic/stress` 文件名删测试。比如 PNG `is_file()` 与 manifest SHA 检查共同防止图和 manifest key 同时消失，应保留。已删除内容限于无效的外观/版本耦合断言。

### 2026-12-05 F 跨 $N_t$ 配对边界与 reader 收据审计

**理论合同：** 对每个最终格 $c$，可以由事前合法的跨体积匹配映射构造联合置信集；也可以分别得到 $S_{16,c}$ 和 $S_{32,c}$，令 $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$。后者用 union bound 保证 $S_{16,c}\times S_{32,c}$ 覆盖，不依赖两套 ensemble 独立，也不要求共同 trajectory ID。两条路线都仍要求同一 Wilson action/显式 $\beta=6$、$16^3$ 空间几何、周期边界、算符/源汇和矩阵归一化相匹配；每个 Nt 内 kernel、R、t 的配对仍按真实 IDs。

| 覆盖路线 | 必须提供 | 跨 $N_t$ 依赖要求 |
|---|---|---|
| 预注册配对 | ID 映射、抽样设计、联合 coverage set 与 alpha 证明 | 按设计建联合集；禁止行号配对 |
| 分别覆盖 | 两个 source roots、每格 $S_{16,c},S_{32,c}$、失败分母、alpha ledger | $\alpha_{16,c}+\alpha_{32,c}\le .0125/28$；无需独立性假设 |

**reader 实现边界（该段为 per-Nt coverage 接线前快照，后由 §“F per-Nt coverage intake 接线”更新）：** PR #6 的 F receipt v4 与 raw matrix NPZ v3 要求显式 `beta_exact="6"`、`spatial_extents=[16,16,16]`、周期时空边界和共同 `normalization_id`；reader 逐 Nt 校验 extent、ensemble ID、有序 IDs/count/hash、共享 setup labels、矩阵轴与有限 `3×3` 复矩阵，且不要求两 Nt IDs 相同。header/source bytes 内部一致不认证发布权威或物理覆盖。该快照提出的 coverage receipt、逐格 alpha ledger 和 planned/valid/failed/abstained 分母，已在后文接入；coverage theorem、joint-spectrum 拟合和污染端点仍需外部 producer/reviewer 证明。

文字诊断：`Nt16/32 raw roots -> receipt v4 + NPZ v3 -> per-Nt coverage receipts/proofs -> ordered-ID denominators + 28-cell alpha sum <= 1/2240 -> q/h/x + model-claim digest -> joint Ω input -> L_pair -> F_ref,L > 0 -> independent review`。reader 可重放 source hashes、ID partitions、alpha sums 与 claim digest；实际 `S16/S32`、谱覆盖证明、矩阵拟合和正参考力仍为 `NOT_COMPUTED`，不得用 synthetic fixture 填生产分母或端点。

### 2026-12-05 F matched-matrix physical metadata header

receipt v4 / raw matrix NPZ v3 现在将 `beta_exact="6"`、`spatial_extents=[16,16,16]`、`spatial_boundary=temporal_boundary="periodic"` 和共同 `normalization_id` 同时绑定到两个 Nt 的 receipt 与矩阵 bytes。reader 对非规范 β、错空间尺寸、非周期边界、两 Nt 归一化错绑或旧 schema fail-closed；两 Nt 的 configuration IDs 仍独立排序并分别 hash，不要求相等。此举关闭的是 setup header 的包内一致性，不认证发布者、采样覆盖或矩阵物理内容。

复用 `test_wilson_evidence_adapter.py` 的现有 reader/ID 测试函数，没有新增测试函数或文件。该快照的定向命令分别得到 `test_force_snapshot_reader_recomputes_qhx_and_rechecks_matrix_counts: 1 passed` 与 `test_raw_matrix_ids_use_overflow_safe_strict_order: 3 passed`；总计 **4 passed**。后续 per-Nt reader 接线与当前测试结果见紧随其后的章节；生产矩阵拟合、共同谱集合、真实 `q/h/x` 覆盖、正 `F_ref,L` 与独立身份审阅仍未完成，物理 lane 状态不变。

### 2026-12-05 F per-Nt coverage intake 接线

reader 现在将两份 per-Nt coverage receipt 与 proof bytes 一起纳入 `spectral_model_truncation` immutable snapshot。每份 receipt 绑定 Nt、split、ensemble、matched-matrix receipt、该 Nt 的 raw matrix、GEVP support 和 proof-byte SHA；要求 planned IDs 被 `valid / failed / abstained` 精确分割，valid IDs 与对应 raw matrix 的 ordered-ID hash/count 一致。alpha ledger 固定包含 24 个 `q/h/x × kernel × corner` 与 4 个 `model × kernel × R` 格；两 Nt 不要求共享 configuration IDs，并逐格检查

$$
\alpha_{16,c}+\alpha_{32,c}\le \frac{0.0125}{28}=\frac1{2240}.
$$

独立 review receipt 现在同时绑定 bridge、两份 coverage receipt 与证明字节；reader 输出逐 Nt 分母和 alpha-sum 表。文本流：`Nt16/32 raw matrices + ordered full denominators -> two bound coverage receipts/proofs -> 28-cell alpha ledger -> per-cell union bound -> joint Ω input -> q/h/x + estimator bridge -> positive F_ref -> independent review`。图文数字会由真实 snapshot 生成；当前测试仅用 synthetic fixture 验证结构/分母/alpha 的可重放性，输出显式 `joint_coverage_certified=false`。reader 不证明 proof bytes 的定理适用性、不重做谱拟合、不认证身份或独立性。

同轮收紧测试体积：不新增测试函数/文件，只在现有 `test_force_snapshot_reader_recomputes_qhx_and_rechecks_matrix_counts` 增加逐 Nt 分母和 alpha-sum 断言。Optimize 删除 `test_optimize_candidate_contract.py` 中 README 固定措辞与 11 个文件名 allow-list；仍遍历 manifest 中所有实际 artifact 并重算 SHA，也保留物理状态、失败分母与来源摘要检查。

生产的匹配矩阵、覆盖定理、实际 24+4 个数值端点、共同谱可行集、q/h/x 到力的 estimator bridge、正 `F_ref,L` 和独立身份审阅仍未提供；不得以此 synthetic receipt 升级 F。状态继续 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 F coverage receipt 与数值声明绑定

补上 per-Nt coverage ledger 与 summary 数值之间的遗漏绑定。两份 coverage receipt 现在都带 `spectral_claim_sha256`，该 digest 覆盖 ordered kernel/corner maps、24 个 q/h/x 数值上界、两项 model truncation bound，以及 estimator bridge 的 claim digest；reader 从捕获的 summary 重算并逐份比对。这样不能保留旧覆盖 receipt 却替换 q/h/x 或 estimator bridge 数字。review receipt 已绑定两份 coverage bytes 与 proof bytes，因此 review 的结构化 claim 同时覆盖这些端点。

复用现有 `test_force_snapshot_reader_recomputes_qhx_and_rechecks_matrix_counts` 加一项错误 claim digest 负控；没有新增测试函数/文件。此改动只绑定声明字节，reader 仍不从矩阵估计 q/h/x、验证 proof theorem 或认证 reviewer 身份。实际谱界、共同覆盖集合、正 reference force 和物理 gate 仍保持 `NOT_COMPUTED` / `NOT_READY/UNCERTIFIED`。

### 2026-12-05 F paired-min 的 joint-set 覆盖备选

对 `min(identity, stout)` 的非光滑 bootstrap 统计量，允许 producer 另交一个来源绑定的 joint confidence set `S_pair`，覆盖两 kernel 的冻结 fit 输入、由样本估计的协方差/selector 及其全部未排除分支，且 `P(theta_true ∈ S_pair) ≥ 1−.00625`。在该集合上向外求
\[
L_{set}=\inf_{\theta\in S_{pair}}\min\{g_{id}(\theta),g_{stout}(\theta)\}.
\]
则在集合覆盖事件上 `L_set ≤ min(g_id(theta_true),g_stout(theta_true))`，无需另证 bootstrap 对 `min` 的一致性。若保留现有 MBB 点估计 `L_pair`，只有在逐次数据包内证明 `L_pair ≤ L_set` 时，才可把它作为同一 `.00625` 覆盖事件下的保守下界；否则直接使用 `L_set` 或弃权。若以 `L_set` 取代 MBB，后续 `L_pair` 统一指 `L_set`，不得对同一统计误差重复扣界。该路线不能通过摘要点值或历史 bootstrap hull 构造 `S_pair`，也不能免除完整失败分母。

在同一个覆盖集 $S_{pair}$、同一冻结 selector/拟合分支和完整未排除 nuisance 域上，有
\[
\inf_{\theta\in S_{pair}}\min\{g_{id}(\theta),g_{stout}(\theta)\}
=\min\left\{\inf_{\theta\in S_{pair}}g_{id}(\theta),\;\inf_{\theta\in S_{pair}}g_{stout}(\theta)\right\}.
\]
因此 producer 可以分别给出两个经过认证的向下外界，再取较小值构造 `L_set`，不必直接优化非光滑的 `min`。两个优化必须使用完全相同的 $S_{pair}$ 及覆盖事件；单个可行拟合点只给各自 infimum 的上界，不能当作所需下界。这个代数分解不提供矩阵、覆盖证明或 reviewer 认证。

F 的其余界仍在同一个 `Omega` 上重算：六个 `(kernel,R)` fit-minus-proxy 分支的全 hull、`R=3−2` 的有符号 model bridge、24 个 `q/h/x` 分量及四个 model cells、`B_k` 和 `F_ref,L=min_k(L_pair−B_k)>0`。独立 review 从 raw `3×3` matrices 重建 `S_pair` 覆盖证明与极值；28-cell alpha、统计/系统误差预算不得因改用该路线而重复或挪用。这个备选只绕过非光滑 min 的 bootstrap theorem，不提供真实 `N_t=16/32` 矩阵、谱/热污染上界或 reviewer 身份。诊断表另列 `coverage(S_pair) | alpha | L_set | L_pair | L_pair−L_set | min_k(L_pair−B_k) | failed/abstained | review`；无生产集合时端点写 `NOT_COMPUTED`。当前 primary 与 `NOT_READY/UNCERTIFIED` 状态不变。

### 2026-12-05 F paired-min 的单侧边际下界充分条件

给共同下标 estimand $\theta_{min}=\min_{k\in\{id,stout\}}\theta_k$（其中 $\theta_k$ 是事前冻结 $L_0$ 下、包含实际拟合/selector 的总体参数），可给两个 kernel 各自构造来源绑定的单侧下界 $\ell_k$，并证明每个实际估计流程满足 $\Pr(\ell_k>\theta_k)\le .00625$。只在同一次生产重放中验证 `L_pair ≤ min(ell_id, ell_stout)` 时，才将 `L_pair` 用作共同下界；令真实参数最小的固定下标 $k_*$（相等时按预登记顺序取值），则

$$\{L_{pair}>\theta_{min}\}\subseteq\{\ell_{k_*}>\theta_{k_*}\},$$

故共同下界的错误概率至多 `.00625`。此论证不要求 identity/stout 样本独立，也不要求非光滑 `min` 的 percentile bootstrap 有效；它只支持这一个共同下界声明，不支持事后挑选后分别报告两 kernel 的置信结论。每个 $\ell_k$ 仍须对其真实依赖链、训练/拟合/selector、所有未排除分支和完整失败分母有效；若现有 `L_pair` 未逐次满足保守性比较则拒绝该门，改用已认证的 `L_set` 或弃权。该门只处理统计下界，后续仍须用同一 $\Omega$ 外包 q/h/x、signed estimator bridge、$B_k$ 与严格正的 $F_{ref,L}$。

诊断表增加 `theta target | ell_id/ell_stout | L_pair | L_pair−min(ell) | per-kernel alpha | selector/dependence receipt | planned/valid/failed/abstained | review`；文本流为 `freeze L0 + estimand -> raw Nt16/32 3x3 matrices -> derive ell_id, ell_stout with simultaneous selector/dependence coverage -> verify L_pair <= min ell -> subtract q/h/x and signed bridge bounds -> F_ref,L > 0 -> independent raw-matrix replay`。现有 v7 reader 仅重放摘要/矩阵结构与算术，不证明 marginal coverage 或 `L_pair` 的概率有效性；因此该充分条件是 producer/reviewer 可选的 coverage proof route，当前 F 生产状态仍 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 Astra 复核后的缺测处理与 C-lineage 异常路径

**F coverage-v2 的当前入口采用完整矩阵计划。** 现行 schema 没有保存“所有可能缺失矩阵补全”或缺测选择机制的类型化证明，因此 reader 现在要求每个 $N_t$ 的 `planned_configuration_ids == valid_configuration_ids`，且 `failed_configuration_ids`、`abstained_configuration_ids` 均为空；任何非空缺测列表都返回 `ABSTAIN`，不把完整分母的集合分割误当成 planned-law coverage。要支持部分矩阵包，producer 必须升级 schema 并绑定事前支持域/选择证明。对有 $m$ 行缺测、共 $n$ 个计划样本、复/实矩阵分量 $j$ 的事前逐行界 $M_{ij}\in[l_{ij},u_{ij}]$，最坏均值端点为

$$
\left[\frac{\sum_{i\in valid}M_{ij}+\sum_{i\in missing}l_{ij}}{n},\quad
\frac{\sum_{i\in valid}M_{ij}+\sum_{i\in missing}u_{ij}}{n}\right].
$$

随后还须在同一 simultaneous event 上与共轭、Hermiticity/PSD 约束相交，并把所有 admissible completion 传播进联合谱域 $\Omega$；若缺测依赖观测值，覆盖证明还须覆盖该 selection mechanism。仅有 planned/valid/failed/abstained 守恒、观测矩阵 hash 或 reviewer 自述不满足这条条件。当前测试夹具改为每个 $N_t$ `planned=valid=8`，并在既有 reader 拒绝测试内保留 `planned=8, valid=8, failed=1` 的显式负例，避免新增测试函数。

**F 的文字诊断：** `Nt16/32 full planned IDs -> raw 3x3 matrices -> per-Nt coverage + 28-cell alpha ledger -> q/h/x and six-branch bridge -> paired-min / L_set lower bound -> B_k -> F_ref,L > 0 -> independent review`; 若有缺测则额外走 `predeclared completion support or selection theorem -> worst-completion Omega -> otherwise ABSTAIN`。报告逐 Nt 列 `planned/valid/failed/abstained | missing-support proof | alpha | Omega | D_min | sup(N-uD) | q/h/x | M_k | L_pair | F_ref,L | reviewer`。无生产矩阵时所有端点为 `NOT_COMPUTED`，状态不升级。

**C-lineage 输入现在 fail-closed。** `owner_id` 与 `reviewer_id` 在比较前各自验证为非空、无首尾空白的字符串；null、数字、列表和空白别名应返回 `ABSTAIN_C_LINEAGE`，不能从 `.strip()` 异常逸出。负例并入现有 C snapshot reader 测试；C 校准源的生成独立性、lineage 和 reviewer 身份仍需原始生产记录与人工复核，字段相异本身不认证独立。

**测试精简复核。** 本次没再按 `stress/diagnostic` 文件名删数学或 source-reader 测试；已有记录删除的历史固定报告 hash、PNG magic/大小、停用统计方法和重复 seed stress 检查继续保留删除。仅复用现有 reader 测试函数覆盖 C malformed ID 与 F 缺测弃权，不新增测试文件或函数。图/数值诊断仍保留在结果报告中，不用 README 固定句子断言冒充行为覆盖。

### 2026-12-05 Astra 补充：F 比值认证与采用的 C/F 默认值

**F 的紧比值认证。** 对预注册 `(kernel,R,T,N_t,sector)` 的每个 `q/h/x` 项，若在同一个 joint spectral set $\Omega$ 上写成 $N(\omega)/D(\omega)$，先证明 $D(\omega)>0$ 对所有 $\omega\in\Omega$ 成立。候选上界 $u$ 只在经向外区间、validated branch-and-bound 或可核验 dual certificate 得到
\[
\sup_{\omega\in\Omega}\{N(\omega)-uD(\omega)\}\le0
\]
时接受。这样保留弱重叠时分子/分母的共同变化，比 `sup(N)/inf(D)` 更紧。producer 可二分 $u$，但每个端点都须保存可重放的分支盒/对偶证明及数值误差；未证上端不得进入 $B_k$。若 $D$ 可为零，须证明分子同步消失且比值仍可识别，或把该分支记失败/弃权。极简回归可并入现有 F reader 测试：$D\in[1/1024,1],N=D/4$ 时差式认证 $u=1/4$；把 $D$ 域扩为包含 0 后不得保留无条件有限上界。无需新测试文件。

**C lane 方法默认冻结。** 以当前 `selected_protocol()` 为执行默认，覆盖早期历史条目中的“待选”候选：$16^4$、周期边界、Wilson gauge action $\beta=6$，single-kernel `spatial_stout_rho0.10_n5` 的有限-$T$ Creutz primary $\chi(2,5)$，单位 dimensionless；APE $\alpha=0.4,n=5$ 只作描述性对照。四个 loop 是 $(R,T)=(2,5),(3,5),(2,6),(3,6)$，共同 planned IDs 上先求四个正有限 ensemble means 再取 log。C/F co-primary 总错误率 `.05` 各分 `.025`；C 预登记 circular-block bootstrap `10,000` draws，主 block length `5`、敏感性 `2,10`，取 interval hull，seed `20261125+L`。无效 draw 比例超过 `1%` 或 dimensionless half-width 超过 `.02` 即弃权。以上冻结计算参数，不自动证明 block bootstrap 覆盖；若 source-specific dependence proof 或独立 interval calibration 缺失，只给描述性 finite-sample estimate，不给确认性区间。

**C 的独立 calibration data lead。** [Ueda 等](https://pos.sissa.it/171/046/pdf)公开报告 quenched Wilson $16^4,\beta=6$ 的 Wilson-loop 矩阵测量，可作为校准数据方线索；论文没有提供本 reader 所需的逐配置原始 bytes、ordered IDs、transition clock/独立 lineage 或本协议的 stout 算符结果，因此还不是 calibration receipt。[DESY shared-lattices 页面](https://www.desy.de/user/projects/Lattice/SharedData.html)列出的历史 $16^3\times32,\beta=6$ configs 标为“可能可用、请联系”；[Takahashi 等](https://arxiv.org/pdf/hep-lat/0204011#page=6)另报告同类 $16^3\times32,\beta=6$ 且测量静态 Wilson loops，但与前述来源是否重合未知，不能按论文篇数视作独立。若取得原始 link bytes，须由冻结算符重测；calibration 与 confirmation IDs 事前分开并由原始生成 lineage 审核。否则使用独立登记的新 calibration chain。现有本地按拓扑荷选出的 Q0/Q2/Q8 convenience configurations 不代表 C ensemble，禁止代用。

**F 的默认预算与产出表。** 沿用所选基态离散力：$R_{mid}=2.5$，stencil $U_0(3)-U_0(2)$，stout 为目标 kernel，identity/stout 的共同有限-$T$ 下界作正参考；候选预算 `q≤1.5%`, `h≤1.5%`, `x≤1%`, model truncation `≤1%`, systematics `≤5%`, statistical half-width `≤5%`, linear total `≤10%`。使用同一覆盖事件要求 $F_{ref,L}=\min_k(L_{pair}-B_k)>0$，并按既定 28-cell、两 Nt alpha ledger 计误差。诊断表列 `Nt | ensemble | planned/valid/failed/abstained IDs | alpha16+alpha32 | Ω digest | D_min | sup(N-uD) | q/h/x | signed force bridge | B_k | F_ref,L | reviewer`；流程为 `Nt16/32 raw 3×3 matrices -> joint Ω -> q/h/x ratio certificates -> signed estimator bridge -> paired L_pair -> subtract B_k -> positive F_ref,L -> independent review`。当前只是方法默认和结构检查，未取得匹配矩阵、真实 calibration/coverage、独立审阅或生产测量；所有物理端点仍 `NOT_COMPUTED`，状态 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 Astra 补充：q/h/x 的弱重叠必要条件

在具有正谱表示的单个污染分量中，若基态分母 $D=wzz^\dagger$、污染分子 $N\succeq0$，投影 $v$ 上的污染比为 $r(v)=v^\dagger Nv/(v^\dagger Dv)$。每个被用到的投影都必须在同一覆盖集合 $\Omega$ 上证明 $v^\dagger Dv>0$；要接受候选上界 $u$，还需证明 $v^\dagger(uD-N)v\ge0$ 对全部允许的 $v,\omega$ 成立。这与 reader 的同域差式检验 `sup_Ω(N-uD)≤0` 对应，单独报告谱 gap、矩阵 PSD 或一个非零点重叠都不够。

若误把 claim 扩为全三维方向的统一有限上界，则必须有 $N\preceq uD$；对 $N,D\succeq0$，其必要条件为 $\ker D\subseteq\ker N$。例如 $D=\operatorname{diag}(1,0,0)$、$N=\operatorname{diag}(0,1,0)$ 都有限且半正定，但 $v=(\delta,1,0)$ 给出 $r(v)=\delta^{-2}$，$\delta\to0$ 时无界。此负例说明为何共同 GEVP 拟合通过不能代替每个实际 bare/kernel 投影的 ground-overlap 证据；无正分母下界或差式证书时，该分支 `ABSTAIN`，不得把形式上的 $q/h/x$ 名称当成有限污染界。诊断输出沿用现有 `D_min | sup(N-uD) | q/h/x | failed/abstained | review` 列，不加新的合成 sweep。

**公开 Nt=32 候选边界。** [RQCD `ens_004_selected`](https://zenodo.org/records/17494830) 页面给出 quenched plaquette $\beta=6.0$、$16^3\times32$、HMC/OMF4、20 steps、$\tau=2$，文件为 755 MB；页面明确称这是为 machine-learning 目的而选出的 configurations。它既不是 C lane 冻结的 $16^4$ 独立 calibration source，也不能单独满足 F 的 $N_t=16/32$ matched spectral package；页面未列本任务需要的复 $3\times3$ 矩阵、complete coverage denominator 或谱 review。没有下载 archive 或检查 payload。DESY 的历史清单本身说明数据“可能可用，需联系”，所以仍只是 acquisition lead，不是已取得的数据。现有 selected Q0/Q2/Q8 convenience files 不升级为 C/F 生产证据。

**2026-12-06 RQCD DOI alias 去重。** 2025 Lattice 2025 演示文稿第 15 页把 `10.5281/zenodo.17494829` 列作 `16^3×32` quenched Wilson 数据集；只读解析该 DOI/Zenodo API 时，`17494829` 返回 HTTP 302 并落到 `17494830`（最终响应 HTTP 200）。规范记录 [`mc://ldg/rqcd/qcdML/ens_004_selected`](https://zenodo.org/records/17494830) 明确说明为 machine-learning 目的挑选的 configuration subset。因此两个编号按同一 acquisition lead 去重，不能计作两条独立链或扩大 calibration denominator。文字流：`presentation DOI 17494829 → redirect 17494830 → same selected-record URI → one lead, no source-denominator change`。未下载文件或读取 payload；这项只核实 catalog identity，不改变 C/F 的 `NOT_READY/UNCERTIFIED` 状态。

只读查询 Zenodo 的 RQCD metadata 还找到 [`ens_001`](https://zenodo.org/records/15018324)：页面列为 quenched plaquette、$\beta=6.0$、$8^3\times16$，archive 为 22.6 GB，license 为 CC-BY-4.0。它是一个公开 Nt16 包线索，但和 `ens_004_selected` 的 $16^3$ 空间几何不匹配；该差异不能靠按配置 ID 配对或重采样消除。页面的 update algorithm 字段写作 `SU(2) heat bath`，具体实现语义仍须以包内 provenance 核验。本次未下载或检查 payload。因此这两条 RQCD 记录不能组成当前 F 的 matched Nt16/32 package，也不提供 C 所需 $16^4$ 校准链；若保留为将来有限体积桥接研究，需先版本化合同并另证体积修正，而不能放宽当前 gate。

### 2026-12-05 Wilson C coverage bytes 与 lineage ID 规范化

C reader 现在要求独立 `coverage_proof` 字节作为必需 source role；proof digest 进入 coverage claim、review source root 与派生结果。C lineage 的 run/state/ancestor/RNG 字符串 ID 拒绝首尾空格，避免不同文本在交集检查时绕过重叠检测；reviewer/owner 比较使用规范化后的文本。文字流程：`captured calibration + comparison lineage -> canonical ID validation and disjointness checks -> positive four-mean box -> bind coverage-proof bytes + review/root -> structural interval -> unauthenticated coverage claim`。同一生产 C reader 集成测试 **10 passed**；F 的 matched-matrix/force snapshot 正反例 **2 passed**。仅扩展既有测试的 proof-authentication=false 诊断，没有增加测试函数。

proof bytes 被捕获和哈希绑定，不等于 reader 已形式验证其中的统计证明；lineage 与 reviewer 身份仍是未认证声明。因此不能把合成 proof 文本、配置 ID 声明或被 source hash 覆盖的 receipt 视作真实独立 calibration 或 coverage。C 仍需可审计的独立 ordered calibration chain、真实四角 loop 与目标 law 兼容证据、依赖/coverage 数学证明及身份核验。F 的 v7 结构路径仍要求同源匹配 `N_t=16/32` 的 `3×3` 谱矩阵，分别绑定 q/h/x、estimator bridge、严格正 `F_ref` 下界、全误差预算和独立 review；真实矩阵、共同覆盖/污染 receipt 与 reviewer 未提供，故 C/F 均保持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-05 C/F 图文诊断复核

| 报告 | 已观察诊断 | 对生产判断的限制 |
|---|---|---|
| [C-lane active-face 与 affine B&B 多种子压力诊断](c_lane_interval_multiseed_stress_20261203_v4/README.md) | 104 个 synthetic boxes 中 102 个得到 conditional B&B 极值区间，1 个因细分预算弃权，1 个投影交集为空。可审计的 1,673 个常规候选值未逃出 B&B 区间；另有 8 个 subnormal 候选因 float 序列化未做点值核验。 | 这只验证有限压力样本中的方法互相包络；不证明一般全局正确性、coverage、校准源独立性或生产 lineage。subnormal 点值仍需有理数接口而不能先转 float。 |
| [C-lane projection/Taylor 区间诊断](c_lane_projection_taylor_20261130_v2/README.md) | 同路径正均值盒与共同模式偏移可形成条件区间；从 score path 选 pilot、path IDs 不匹配、非正均值或 subnormal pilot 都显式弃权。 | 它是副诊断，不改变已冻结的有限-$T$ Creutz primary、MBB `L={2,5,10}` coverage 与 `.02` 精度门；不得把 pilot 区间替换成确认性 calibration。 |
| [F-lane ground-force 公式交叉核对](f_lane_ground_force_crosscheck_20261130_v1/README.md) | 构造的正谱例给出有限-$T$ 到基态力的校正区间；时间依赖振幅负控暴露模型假设失效；错误 stencil、混合 kernel 和非正迹角点均弃权。 | 全部输入均为构造值；生产矩阵分母仍 `planned/valid/failed/abstained=1/0/0/1`，没有匹配 `N_t=16/32` 输入或污染界。 |

文字流：`独立 C calibration bytes + lineage -> positive four-mean box -> coverage/reviewer -> finite-T interval`；`matched 3×3 Nt16/32 matrices -> common spectral set -> q/h/x + signed estimator bridge -> positive F_ref lower bound -> independent review`。新报告没有填入 calibration 或物理分母；两条 lane 仍 `NOT_READY/UNCERTIFIED`，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`。

![C-lane 多种子 active-face 与 affine B&B 区间宽度](c_lane_interval_multiseed_stress_20261203_v4/active_face_vs_affine_bnb_stress.png)

### 2026-12-05 公开 Wilson 配置线索复查

[DESY Shared Lattices 清单](https://www.desy.de/user/projects/Lattice/SharedData.html)列出 quenched `β=6.0` 的 `16³×32`（149 configs）和 `16³×24`（100 configs），以及 Bernard–Soni `16³×39`（19 configs）。页面说明条目来自历史共享、数据可能仍可使用并需联系；页面没有当前下载包、ordered configuration IDs、更新记录或本任务的 link/spectral receipts。该线索与 C primary 冻结的 `16⁴` 几何不同；`16³×32` 也不能单独构成 F 所需 matched `N_t=16/32` 矩阵对。此次只检查了 landing page，没有下载或读取 payload，也没有联系数据持有人。因此它只进入 acquisition lead，不改变 calibration/source denominator 或 `NOT_READY/UNCERTIFIED` 状态。

另一条几何更匹配的获取线索是 [quenched SU(3) ghost-propagator study 的参数表](https://arxiv.org/pdf/hep-lat/0506031#page=9)：论文报告 Wilson action 下 `β=6.0, 16⁴` 有 1,000 个 configurations，并说明 10,000 updates thermalization、每 100 sweeps 留一个配置。它比 DESY 清单更接近 C 的几何与耦合，但现读到的是论文方法/参数，不是 raw-link 数据发布；也没有 ordered IDs、trajectory/RNG lineage 或与本项目 comparison source 不重叠的证明。不能按论文样本数补 calibration denominator。后续只需查找该 run 的公开 raw archive/数据发布；找到后先核对链身份及 disjointness，再按冻结 stout kernel 重测四角 loops，否则维持 `NOT_READY`。

F 的更具体候选组合是 [Doi et al. quenched thermal study](https://arxiv.org/abs/hep-lat/0309124) 报告的 standard Wilson action、`β=6.0`、`16³×N_t`（含 `N_t=16`，每个 lattice 100 configurations），加上上列 DESY `16³×32, β=6.0` 条目。它们在已报告的 action、耦合和空间范围上可作为匹配候选，但当前仅有论文/目录元数据；Nt=32 记录是否与该论文的生成链相同、两份数据是否 disjoint、raw link bytes 是否仍可获取，均未知。两篇论文或两个目录条目不自动等于独立 source，也没有任何 `3×3` spectral matrices、q/h/x 界或 contamination receipt。把这对记录作为一次定向 raw-archive 核验目标；取得原始包后先审 ID/trajectory/RNG lineage 和共同参数，再重算矩阵，否则 F 保持 `NOT_READY/UNCERTIFIED`。

### 2026-12-06 官方 ILDG/JLDG 目录范围核验

[DESY 的 ILDG metadata indices](https://hpc.desy.de/ildg/metadata_indices/) 当前列出 JLDG facet navigator、LDG 简单列表和图形搜索入口，并提示 JLDG facet 页面可能不是最新状态；[JLDG 数据集索引](https://www.jldg.org/ildg-data/index.html) 自述当前列有七组数据，逐项介绍的是 dynamical 2+1-flavor 或 two-flavor ensembles，没有列出与本任务匹配的 quenched Wilson `β=6.0` `16⁴` C 校准源，也没有 F 所需的 matched `16³×16/32` 对。JLDG 页面说明配置以 ILDG/QCDml 元数据登记，成员可由 ILDG/JLDG 服务访问。本段 landing-page 观察本身不代表全库检索；随后通过该页实际指向的 JLDG facet API 查询 `beta=6.0`，结果见下段。尚未登录获取文件、查询其他区域 catalog、下载或检查 payload。因此当前能排除的是这两个已核验索引当前返回的匹配项，不能推出全部 ILDG 区域网格或历史公开档案中不存在此类配置。

图文收口：`公开目录索引 -> 未见精确 C/F 生产包 -> 已有论文/历史清单仍为 acquisition lead -> 无 ordered IDs、raw link bytes、lineage 与谱/污染收据 -> 不进入分母或 calibration -> NOT_READY/UNCERTIFIED`。因此没有新增生产输入或测试；下一次目录核验应只在能取得具体 QCDml ensemble/configuration XML 与 LFN 列表时继续，并先比对 action、耦合、几何、配置 IDs 和祖先链，再决定是否下载并重测。C/F 的冻结 estimand、既有误差预算及 `physical_score=null` 不变。

对 [JLDG QCDml Faceted Navigation](https://www.jldg.org/facetnavi/) 页面源码所指向的官方 `getensemble.php` 做了只读 POST 查询：`beta=6.0` 返回两条记录，均为 `[16/16/16/32]`、`treelevelSymanzikGluonAction (beta=6.0)`、`nf=2+1` 的 QCDSF clover 系综，URI 分别为 `mc://ldg/qcdsf/clover_nf2p1/b6p00kp12200kp12200-16x32` 和 `mc://ldg/qcdsf/clover_nf2p1/b6p00kp12250kp12250-16x32`；同一接口以 `beta=6.0, numberOfFlavours=0` 查询返回 0 条。这比目录 landing page 更具体：当前 facet 索引内 `16³×32` 几何有候选记录，但其动力学夸克数和 tree-level Symanzik gauge action 均不符合 C 的 quenched Wilson plaquette 源，也不能充当 F 的 matched Wilson Nt16/32 对。查询只读 metadata 响应，未取 XML/LFN 或配置文件；索引完整性仍受页面“可能不是最新”的提示限制。于是这两条记录也不加入校准/矩阵分母，现有 `NOT_READY/UNCERTIFIED` 结论不变。

### 2026-12-06 精确 Wilson 文献线索复核（仍非数据 intake）

补查了 [Bali–Schilling 的标准 Wilson SU(3) 静态势研究](https://arxiv.org/abs/hep-lat/9210003)：它报告 `β=6.0`，包含 `16⁴` 与更大体积的有限体积研究，可作为寻找 gauge-link 发布物或向原数据持有人申请的具体线索。论文页面没有本任务可下载的 raw link 包、ordered configuration IDs、trajectory/RNG lineage 或逐配置四角 loop 数组，因此参数和静态势点值不能填入 C/F 分母。`β=6.0,16⁴` 的 500-config de Forcrand–Pepe 线索已在上方 2026-12-05 段登记；本次没有发现它的 raw 配置发布。

[Giordano–Meggiolaro 的 30,000-configuration `16⁴,β=6.0` 研究](https://arxiv.org/abs/0808.1022)观测的是两个 Wilson-loop 的相关函数，用于 dipole–dipole scattering；它与本 C lane 的单矩形有限-$T$ Creutz ratio 不同，也没有本合同的 per-configuration source bytes 和 IDs。故这些文献只缩小了后续 archive/持有人查询范围，不填 C calibration 或 F matrix 分母；本次未下载 payload、未联系作者、未改变 `NOT_READY/UNCERTIFIED` 与封存数据边界。

文字诊断：`β/action/geometry paper metadata -> candidate source lead -> no raw bytes + no ordered IDs/lineage -> no source-bound remeasurement -> denominator unchanged`。若后续找到原始包，先核验可下载字节、configuration identity、action/geometry 与来源链；仅参数表、图、Creutz 点值或配置总数仍不能闭合 C/F。

### 2026-12-06 C-lane 精确二项覆盖校准候选

若无法为冻结 circular-block interval 直接证明覆盖率，可事前冻结以下独立校准方案。先由独立 reference source 给出同一目标均值的区间 $J$，并证明 $P(\mu\notin J)\le\alpha_{ref}=0.00625$。再从与 confirmation 同目标路径律、同样本长度和同一冻结 `L={2,5,10}` hull 程序的独立整轨面板生成 $n$ 个校准区间 $I_i$；把 invalid draw、拟合失败及弃权一律计作 `J\nsubseteq I_i`，不删分母。令 $k=\sum_i1\{J\nsubseteq I_i\}$，用单侧 exact Clopper–Pearson 上界
\[
U_{CP}=\operatorname{Beta}^{-1}(1-\alpha_{cal};\ k+1,n-k),\qquad \alpha_{cal}=0.00625,
\]
并仅在 $U_{CP}\le q_0=0.0125$ 时允许进入未观察的 confirmation。这里若 $J$ 覆盖真均值且 $J\subseteq I_{conf}$，则 $I_{conf}$ 必覆盖真均值；故放行且 confirmation 漏覆盖的联合概率不超过 $\alpha_{ref}+\alpha_{cal}+q_0=0.025$。零次校准失败时 $U_{CP}=1-\alpha_{cal}^{1/n}$，至少需要 **404 个相互独立的完整校准面板**；$n<404$ 或 $U_{CP}>q_0$ 时此路线不得放行。404 只是零失败的最小面板数，不是当前生产样本数或物理测量结果。

校准面板间独立、校准与 confirmation 同分布必须来自独立链 lineage/RNG/目标律证明，或另一条覆盖整个校准—确认联合抽样的定理；同一链切片、不同 seed 字符串、trajectory ID 不重合或增加 bootstrap draws 都不满足自动独立条件。若 $J$ 或确认 procedure 的选择使用 calibration 数据，必须纳入同一联合概率账本；$k=n$ 时定义 $U_{CP}=1$，其余使用上述 Beta 分位数。输出表列 `reference root/J/alpha | calibration root | planned/valid/failed/abstained panel IDs | k,n,U_CP | q0 | confirmation root | total alpha | reviewer`，文字流为 `independent covered J -> independent full-path panels -> CP upper failure bound -> unseen confirmation or ABSTAIN`。这是减少研究者选择的可计算方案；缺真实 reference、404 个有效独立面板和独立审阅时 C 仍 `NOT_READY/UNCERTIFIED`。

### 2026-12-06 F-lane signed q/h/x 的共同谱乘积外包

在现有 matched $N_t=16/32$ 的同一个 simultaneous spectral feasible set $\Omega$ 上，可用乘积比直接保留四角相关性。按冻结 stencil 符号 $s_c\in\{-1,+1\}$，令 $z_c=q_c+h_c+x_c\ge0$，并定义
\[
P_+(\theta)=\prod_{c:s_c=+1}(1+z_c(\theta)),\qquad
P_-(\theta)=\prod_{c:s_c=-1}(1+z_c(\theta)).
\]
则 $\Delta_{qhx}(\theta)=\sum_cs_c\log(1+z_c)=\log(P_+/P_-)$. 若能用有理 $0<l\le u$ 与外向全域求界证明
\[
\sup_{\theta\in\Omega}(P_+-uP_-)\le0,\qquad
\sup_{\theta\in\Omega}(lP_--P_+)\le0,
\]
且 $P_->0$ 在全 $\Omega$ 成立，就有 $\Delta_{qhx}\in[\log l,\log u]$；最终对数再作定向外舍入。实现可在共同谱 box 上以 rational interval/Bernstein 或 branch-and-bound 验证两个多项式不等式；所有未决子盒继续并入界或触发弃权。共同因子可在 $P_+/P_-$ 中精确抵消，但不能跨不同谱分支拼出虚假的抵消。

该方法可收紧 signed force bridge，不替代 finite-$T$ 到基态 estimator bridge $M_k$、两种 kernel 全部四角的正谱约束、$L_{pair}$ 覆盖或 $F_{ref,L}>0$。报告仍逐角列 q/h/x 供各自误差预算审计，同时增加 `Omega cell | P+ interval | P- lower | l/u | polynomial residual upper | log interval | unresolved cells | reviewer`；文字流为 `matched Nt16/32 matrices -> one joint Omega -> q/h/x -> P+/P- enclosure -> outward log -> add estimator/model bridge -> positive F_ref or ABSTAIN`。没有真实 $3\times3$ matrices 与共同覆盖定理时端点均为 `NOT_COMPUTED`，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`。

### 2026-12-06 Astra 理论补充：C-lane 全轨校准的 iid 与可交换路线

除了已有 exact Clopper–Pearson 失败率上界路线，还可冻结更小的“放行且末次漏覆盖”风险方案。设独立 reference 区间 \(J\) 覆盖同一个有限-\(T\) Creutz 均值 \(\mu\) 的概率至少 \(1-\alpha_{ref}\)，取 \(\alpha_{ref}=0.00625\)。在给定 \(J\) 后，预先固定 \(n\) 个校准整轨区间 \(I_1,\ldots,I_n\) 和一个从未观察的 confirmation 整轨 \(I_{n+1}\)；要求这些面板同目标路径律、相同样本长度和冻结 MBB hull 程序下 iid。定义 \(E_i=1\{J\nsubseteq I_i\}\)，无效 draw、拟合失败和 abstain 一律算 \(E_i=1\)。只有前 \(n\) 项全零才放行，且不得多次换组/重复确认后择优。

给定真实条件失覆盖率 \(q=P(J\nsubseteq I_i\mid J)\)，独立性给出
\[
P(E_1=\cdots=E_n=0,\ E_{n+1}=1\mid J)=q(1-q)^n
\le \frac{n^n}{(n+1)^{n+1}},
\]
其最大值在 \(q=1/(n+1)\) 处取得。要把校准与末次确认的联合错误放行概率压在冻结 \(q_0=0.0125\) 内，\(n=29\) 足够，界约为 \(0.0124711\)；\(n=28\) 的界约为 \(0.0129087\)，不够。加上 reference 失覆盖预算后总界约为 \(0.0187211<0.025\)，余下预算只能按事前方案分配或保持未用。该保证是无条件的联合错误放行界，不是“放行后区间条件覆盖率”保证，也不构成对总体 \(q\) 的 CP 置信上界；已有 CP 路线仍按其 404 面板语义单独保留，两者不得混搭或择优报告。

上式的 `n=29` 结论只适用于给定 \(J\) 后完整面板误差指标 \((E_1,\ldots,E_{n+1})\) 条件 iid。若可证明的只有 \((E_1,\ldots,E_{n+1}\mid J)\) 可交换，则
\[
P(E_1=\cdots=E_n=0,E_{n+1}=1\mid J)
=\frac{P(\sum_{i=1}^{n+1}E_i=1\mid J)}{n+1}
\le \frac{1}{n+1}.
\]
上界在恰有一个失败、失败位置均匀时可达。冻结 \(q_0=0.0125\) 时，可交换路线至少需 \(n=79\) 个校准面板（\(1/80=0.0125\)；\(n=78\) 不足）；加上 \(\alpha_{ref}=0.00625\) 后联合错误放行界为 \(.01875<.025\)。这是无条件的联合错误放行界，不是放行后的条件覆盖率保证。该替代路线不要求校准面板之间 iid，但仍要求 reference \(J\) 独立覆盖、面板全轨在给定 \(J\) 后可交换、样本长度和算法冻结、仅一次 confirmation；不同 seed 或无交 configuration IDs 不会自行证明可交换性。不得把可交换公式的 `n=79` 与 iid 公式的 `n=29` 混用。

诊断表列 `law=iid/exchangeable | J/root/alpha_ref | calibration root | planned/valid/failed/abstained | E_1...E_n | confirmation root/E_(n+1) | n threshold/bound | total alpha | reviewer`。文字流为 `independent covered J -> frozen full-trajectory panels -> verify conditional iid or exchangeability -> zero calibration misses -> one unseen confirmation -> joint false-release bound or ABSTAIN`。没有独立来源、ordered IDs、路径律/覆盖 proof 与独立审阅时 C 仍 `NOT_READY/UNCERTIFIED`，不填 production denominator。

### 2026-12-06 Astra 理论补充：F-lane block-Hankel 正谱必要条件

对固定 \(N_t\)、\(R\)、相同的三算符基底和归一化，若 transfer-trace 矩阵有正谱表示
\[
C_{N_t}(t)=\sum_\ell \lambda_\ell^t B_{\ell,N_t},\qquad
B_{\ell,N_t}\succeq0,\quad \lambda_\ell>0,
\]
则相邻三时刻构成的 \(6\times6\) block-Hankel 矩阵
\[
H_t=\begin{pmatrix}
C(t)&C(t+1)\\
C(t+1)^\dagger&C(t+2)
\end{pmatrix}\succeq0,
\]
因为每个谱项对 \((u,v)\) 的二次型等于 \(\lambda_\ell^t (u+\lambda_\ell v)^\dagger B_{\ell,N_t}(u+\lambda_\ell v)\ge0\)。\(\lambda_\ell\) 可以大于 1；这一条件不依赖把热绕回项误设为零。Nt=16 与 Nt=32 各自建立自己的矩阵块，不能把不同时间边界/归一化的切片混拼。

可把 H PSD 作为共同谱可行域 \(\Omega\) 的一个必要约束；用固定复有理向量 \(w\) 和同时覆盖的矩阵外盒，若能严格证明 \(\sup_{\theta\in\Omega} w^\dagger H_t(\theta)w<0\)，则排除该盒内全部正谱解释。反之 H PSD 只说明通过必要条件，不证明有限态模型正确或激发态污染小。带噪样本矩阵的负特征值不能直接作物理否决；须在源绑定的 joint confidence set 上作 outward bound。若 operator basis 随时间改变或矩阵规范/尺度未固定，此检查弃权。

诊断按 Nt、R、t、basis/normalization digest、H eigenvalue enclosure or fixed-w quadratic interval、unresolved cells、coverage alpha、reviewer 出表，并用文字流 matched 3x3 Nt16/32 matrices → separate normalized trace sequences → joint positive-spectral Omega + Hankel checks → q/h/x simultaneous bounds → signed force bridge M_k → F_ref,L>0 or ABSTAIN。Hankel 条件只是收紧 \(\Omega\) 的数学筛查，不替代 q/h/x、有限温至基态估计量桥、正参考力下界或独立 review；真实谱输入仍未见，F 维持 GROUND_STATE_FORCE_UNCERTIFIED、NOT_READY/UNCERTIFIED、physical_score=null。

### 2026-12-06 Astra 补充：无 eigengap 假设的 GEVP 投影比值包络

对每个固定 `Nt,R`、相同的三算符基底与归一化，若同一个 source-bound simultaneous matrix set \(\Omega\) 上可证明 \(C(t_0;\theta)\succ0\)，并对待用时间片给出端点为有限实数且满足 \(0\le\ell_t\le u_t\) 的全域矩阵序界

\[
\ell_t C(t_0;\theta)\preceq C(t;\theta)\preceq u_t C(t_0;\theta),\qquad \forall\theta\in\Omega,
\]
则任意非零投影向量（包括由同一数据选出的 GEVP 方向、简并/近简并时不唯一的本征向量）均满足 \(\ell_t\le v^\dagger C(t;\theta)v/[v^\dagger C(t_0;\theta)v]\le u_t\)。可以用固定归一化下的有理矩阵区间、严格正的 denominator lower bound 与向外 PSD 检查证明这组不等式，无需先证明 eigengap。该路线只包住投影后的矩阵比值，可供六分支 fit-minus-proxy hull 使用；它不认证裸算符 overlap `q`，也不替代逐项 `q/h/x` 上界、matched `Nt=16/32` raw matrices、联合 coverage、finite-T-to-ground-force estimator bridge、正 \(F_{ref,L}\) 或独立 review。

诊断表增加 `Nt/R/t0/t | basis+normalization digest | C(t0) lambda_min lower | ell_t/u_t | PSD residual enclosure | unresolved cells | fit-minus-proxy hull | coverage alpha | reviewer`；文字流为 `matched raw 3x3 matrices -> one joint Omega -> positive C(t0) -> Loewner ratio bounds -> all GEVP directions covered -> fit bridge + q/h/x -> F_ref,L>0 or ABSTAIN`。matrix box 或 PSD 残差有未决子域时保留在 hull 或弃权；没有真实矩阵和覆盖收据时均写 `NOT_COMPUTED`，F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`、`NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-06 测试代码瘦身：删除 README 固定短语断言

与 Optimize 一起删除的 Wilson 文案断言只检查报告中是否出现 Text flow、某个 td 解释短语、以及 gap/overlap 报告对 primary/comparison 的固定句子。合同协议字段、数值负控、完整分母、图像和 source/artifact hash 检查保留；报告图文保留。本轮不运行测试，也不删除仍支撑谱可行性或 fail-closed 的数值测试。

### 2026-12-06 测试精简：移除已停止 F-lane profile 支线的专项测试

删除 5 个只覆盖 `three-static` overlap-profile 支线/合成报告 helper 的测试文件：`test_wilson_f_lane_three_static_identifiability_screen.py`、`test_wilson_f_lane_three_static_nonlinear_overlap_profile.py`、`test_wilson_f_lane_three_static_overlap_profile.py`、`test_wilson_f_lane_three_static_overlap_profile_calibration.py`、`test_wilson_f_lane_three_static_stratified_profile_screen.py`，合计 294 行。依据是本 TODO 已记录该 profile procedure 在 omitted-vacuum、near-degenerate/weak-overlap 和依赖噪声上的覆盖/完整率 no-go，且明确停止对同一 procedure 堆 solver/seed；它不进入当前 v7 producer/reader/F gate。保留源码、已生成图文报告和 no-go 数值记录供审计；保留当前 two-sector/three-static forward candidate、raw-matrix intake、transfer reader、q/h/x、force bridge 与 fail-closed gate 的活动测试。此次未运行测试；删除的是停用方法测试，不代表相关代码或物理路线通过验证。

文字诊断：`profile synthetic coverage/fit tests -> documented no-go + no production-gate consumer -> remove 5 test files / 294 LOC -> preserve source, reports, forward-fit and active gate tests -> C/F status unchanged`。本轮只做文件/文档边界核对与 whitespace 检查；完整或定向测试未运行。

### 2026-12-06 精简停用 Wilson 合成噪声测试

从 `tests/test_wilson_f_lane_pivot_chart_exact_zero.py` 删除 `test_multireplicate_noise_levels_scale_the_same_seeded_innovations` 和其唯一用途的 `f_lane_pivot_chart_exact_zero_multireplicate_screen` import。该检查只验证历史 synthetic helper 对相同 seeded innovations 作常数缩放的代数关系，不进入当前 F producer/reader/force gate；相应报告与原始诊断代码保留。保留同文件的 Hermitian/exact-zero 输入复现和 exact-zero pivot 对 fixed-chart 下界的物理编码回归。文字流：`inactive seeded-noise scaling identity -> remove one test/import -> retain exact-zero and Hermitian coverage -> F gate/evidence unchanged`。未运行测试。

本轮还从 `test_wilson_f_lane_multistratum_screen.py` 删除 3 个只绑定历史 helper 文件名的断言；保留分层、seed、真值变换及有限样本诊断检查。

### 2026-12-06 追索补充：SESAM 对 Bali–Schilling–Wachter quenched run 的引用

对照阅读 [SESAM 的 1996 年 static-potential 论文](https://arxiv.org/pdf/hep-lat/9604014#page=6)与其参考文献页后，确认一个更具体的 archive 追索点：§4 报告 quenched `β=6.0, 16⁴` run 有 570 个 configurations，并使用 link integration；参考文献 [21] 将该数据归于 G. S. Bali、K. Schilling、A. Wachter 的 “in preparation” 工作。该描述应与本文件已有 Bali–Schilling–Wachter lead 合并视为同一潜在 source lineage，**不能另算一条独立链或叠加 570 个 calibration IDs**。

目前论文只给 run 元数据和已分析的势能流程；没有逐配置 gauge-link bytes、ordered IDs/trajectory clock、checksum/lineage，也没有本任务所需冻结 stout kernel 下的 `(W25,W26,W35,W36)` 配对 loop means。link-integrated published potential 不能重建这些逐配置输入；文中也未提供匹配的 `N_t=32` `3×3` transfer-trace matrices、q/h/x joint bounds 或 finite-T-to-ground-force receipt。因此这是可定向查询该 run 的档案/作者论文线索，不是 C calibration source、F spectral source 或生产覆盖证明；本轮未联系作者、未下载 payload，也未改变任何分母。

文本诊断：`1996 paper §4: 570 × (16⁴, β=6.0) quenched run → ref. [21] Bali–Schilling–Wachter → no raw-link/ordered-ID package located → no C loop path or F matched spectral matrices → retain one acquisition lead; C/F NOT_READY/UNCERTIFIED`。


### 2026-12-06 独立理论复核、source screen 与测试精简

`gpt-6.2-sol` 独立复核确认 C 的四正均值盒到 Creutz 区间 containment、独立 calibration 的抽样律要求，以及 F 的共同谱集合、`q/h/x` 力单位传播、signed fit/proxy/ground bridge 和 `F_ref,L>0` 判据均已写入合同。仍缺 C 独立校准链的原始字节/IDs/coverage 与 F 的 matched `N_t=16/32` 复 `3×3` 矩阵、谱和估计量覆盖来源及独立 review。

本轮对 `OSU_Q60a` 做精确名称的公开检索，找到的仍是旧 Gauge Connection 的历史取数记录：论文提到有研究使用首批 54 和 80 个配置；另一篇配置表报告该组为 quenched Wilson、`16^3×32`、100 configurations，并说明来源为 Gauge Connection（[2001 论文](https://arxiv.org/pdf/hep-lat/0108007#page=17)、[2004 论文](https://arxiv.org/pdf/hep-lat/0406019#page=10)、[配置参数表](https://ctp.itp.ac.cn/EN/PDF/11321#page=2)）。这些是不同论文中的使用记录，不可把 54/80/100 当作可合并的独立分母；本轮搜索没有定位到可下载 raw-link 包、ordered IDs、checksum 或 lineage。几何 `16^3×32` 也不满足 C 的 `16^4` calibration 设置，且不能替代 F 所需的 matched `N_t=16/32` 原始谱矩阵。诊断流：`paper metadata -> historic archive lead -> no raw package/IDs -> no calibration or matched spectra -> C/F NOT_READY`。这不是“数据不存在”的证明；未下载 payload、未联系持有人。网页读取 [历史 Gauge Connection API](https://qcd.nersc.gov/nersc/api/files/OSU_Q60a) 返回不可访问，shell `curl -I` 则明确返回 `Could not resolve host: qcd.nersc.gov`；这只证明当前解析/访问路径失败，不证明远端数据已删除。

### 2026-12-06 继续清理已 no-go 的 F-lane Gaussian max-T screen 测试

依据前文已冻结的 `NO_GO_FOR_THIS_GAUSSIAN_PARAMETER_MAXT_CANDIDATE` 与五-strata screen 停止决定，删除 3 个仅覆盖这一停用 synthetic estimator/screen 的测试文件：`test_wilson_f_lane_multistratum_screen.py`、`test_wilson_f_lane_qhx_maxt_interval.py`、`test_wilson_f_lane_qhx_maxt_screen.py`（198 行，12 个 test 函数）。这些测试只检查旧 Gaussian-parameter max-T 区间及其历史 DGP/报告生成；该方法的 60-panel screen 两种区间均为 0/60 familywise success，且不进入当前 v7 reader 或 F force gate。保留原始 screen 源码、protocol、panel 数据和图文 no-go 报告，供审计；不删除当前 transfer-trace reader、正谱/`q/h/x`、ground-force bridge、分母和 fail-closed 测试。

文字诊断：`frozen five-strata Gaussian max-T -> 0/60 familywise successes -> documented no-go -> remove 3 stale test modules / 198 LOC -> preserve source + protocol + panels + figures -> current F intake unchanged`。本轮未运行测试；matched `N_t=16/32` 复 `3×3` 矩阵、联合 `q/h/x` 覆盖、有限温到基态力 estimator bridge、正 `F_ref` 下界和独立 review 仍未到，因此 F 保持 `GROUND_STATE_FORCE_UNCERTIFIED`，C/F 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-06 精确公开目录检索补充：Bernard–Soni 16×39 线索

按 Wilson β=6.0、quenched、16×16 与 raw gauge configurations 精确检索到 DESY 的历史 Shared Lattices 清单。清单称 Bernard–Soni public-domain configs 中有 `16by39, β=6.0, 19 configurations`，并说明这些旧共享数据“可能可用”，需联系清单中的持有人；同页另列 Kogut 的 `16^3×32, β=6.0, 149 configurations`。[清单原文](https://www.desy.de/user/projects/Lattice/SharedData.html)（页面标注最后更新于 1996-12-16）。

`16by39` 不是 C lane 冻结的 `16^4` calibration geometry，也不是 F lane 所需匹配空间体积的 `N_t=16/32` 矩阵对；19 个配置亦未提供 loop bytes、ordered IDs、RNG/祖先 lineage、四角正均值覆盖、复 `3×3` transfer matrices、`q/h/x` 与 force bridge。网页没有直接 LFN/checksum 或可下载 package。本轮未联系持有人、未下载任何数据；此条只作 archive acquisition lead，不能计入任何 planned/valid 分母或 calibration/spectral receipt。

文字流：`历史目录条目 -> 16×39 / 19 cfg / β=6.0 -> 几何及分母不符 + 无 raw IDs/checksums -> 不进入 C/F intake -> 当前证据缺口不变`。

### 2026-12-06 新的 C-lane 几何线索：Sternbeck S-4

对 `hep-lat/0609016` 学位论文做了定向全文核查。论文 §4.1.1 说明其 quenched 样本由标准 Wilson gauge action 生成；Table 4.1 的 S-4 条目给出 `β=6.0, 16⁴, 40 configurations, N_cp=30`，并说明热化 update cycle 为一次 heatbath 加四次 micro-canonical over-relaxation。[论文与表格](https://arxiv.org/abs/hep-lat/0609016) 因而 S-4 是一个比历史 16×39 更接近 C lane 冻结几何/作用量的来源线索，但论文只列研究样本统计和分析结果，没有给出逐配置 gauge-link 原始字节、ordered IDs/trajectory clock、RNG/初态、checksums 或本项目冻结 stout kernel 下的四角 Wilson-loop 序列。`N_cp=30` 是每配置的 gauge-copy 数，不能算成 30 条独立 Markov 样本，也不能与 40 configurations 相乘扩充分母。

因此 S-4 目前仅是待 acquisition 的候选 C lineage，不是独立 calibration receipt；只有拿到 immutable raw-link root 和 ID/updater/coverage 记录后，才可检查它与 development/confirmation 的 ancestry 是否分离并重算 loop means。论文所列 β=6.0 的 `32⁴` 样本与 `16⁴` 的空间体积不同，且没有 matched `N_t=16/32` 复 `3×3` transfer-trace 输入，不能填 F lane。当前本地 `data/` 清点只有 `lattice2025_16c32/Q0.pt`, `Q2.pt`, `Q8.pt`，未见 S-4 links 或 F 的矩阵包。

诊断流：`thesis S-4 metadata -> exact β/action/16⁴ geometry + 40 configs -> no raw links/IDs/loop measurements -> C source remains NOT_COMPUTED; 32⁴ is not matched F pair -> F spectral package absent -> independent acquisition/replay/review still required`。下一位 agent 若收到包，先固定 manifest/root 和全 planned IDs，再按真实 trajectory clock 审 lineage、重算四角均值盒与 coverage；F 另需同空间体积 matched `N_t=16/32` 原始复 `3×3` 矩阵及共同 `q/h/x`、estimator bridge 与独立 reviewer。未下载 payload、未联系数据持有人、未改分母或运行测试；C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-06 C-lane Wilson-loop aggregate lead：Bowler et al. 1985

定向检索到 Bowler et al. 关于 SU(3) Wilson loop 的 [1985 论文全文](https://noah.nrw/ubbihs/download/pdf/5115016)。论文说明 β=6.0 的 `16⁴` 样本有 60 个配置，配置相隔 112 次 pseudo-heatbath sweeps；loop 采用 multihit 方差缩减。Table 1 恰好列出 C 主点所需四个 loop 的发表均值与边际误差：

| loop | 发表均值 ± 报告误差 |
|---|---:|
| $\bar W(2,5)$ | $0.030188(69)$ |
| $\bar W(2,6)$ | $0.016592(44)$ |
| $\bar W(3,5)$ | $0.011151(43)$ |
| $\bar W(3,6)$ | $0.005518(28)$ |

只将四个已舍入发表均值代入本 TODO 的 signed log stencil，得到未涂抹的发表点值 $\chi_{\rm table}\approx0.10499$。这是由表格重算的交叉检查，不是当前 stout `(R,T)=(2,5)` estimator 的生产结果。四个 marginal errors 未给 joint covariance/逐配置值，无法重放 paired MBB、联合覆盖盒或 `.02` 半宽与 containment 门；即使可用 multihit 估计非涂抹 loop，也不能据此替代 `spatial_stout_rho0.10_n5` 的目标 observable。论文还明确说其采样未见相关不等于排除更长时间尺度相关，且该分析使用了与先前研究相同的 gauge-configuration set；这两篇论文/两种分析不可合并算作独立 calibration 链。[表格与相关性说明](https://noah.nrw/ubbihs/download/pdf/5115016#page=2)

当前只发现已发表聚合表，没有逐配置 gauge links/loop rows、ordered IDs、完整 updater/RNG/初态或 covariance package；也没有 F 所需 matched `N_t=16/32` 复 `3×3` transfer matrices。下一位 agent 可把此 lead 用于有限-$T$ central-value cross-check；若得到原始包，先审与先前 MCRG 研究的共同 lineage、重算冻结 stout loops，再处理真实 path coverage 与独立 calibration split，未完成前不得把此来源加入 planned/valid 分母。文字流：`16⁴ β=6.0 / 60 cfg / table has four corners -> rounded non-stout χ≈0.1050 -> no raw members/covariance/lineage receipt -> C calibration NOT_COMPUTED; no matched Nt pair -> F NOT_COMPUTED`。未下载数据、未联系作者、未改物理状态。

### 2026-12-06 matched-Nt 公共 ensemble 再筛查：LATTICE2025/RQCD 与 Shared Lattices

检查 LATTICE2025 的公开代码说明及其直接引用的两个 Zenodo 记录后，确认一个部分 F-source lead：`ens_004_selected` 是 quenched SU(3) plaquette、`β=6.0`、`16^3×32`，记录注明 HMC/OMF4；它作为“selected configurations”数据发布。仓库还引用 `ens_001`，其记录为 `8^3×16`、`β=6.0`、quenched、SU(2) heat bath。因空间边长不同，后者不能与 `16^3×32` 组成本合同要求的同空间体积 `N_t=16/32` 对；两条记录也没有本任务的逐块复 `3×3` transfer-matrix measurements。当前 checkout 的 `Q0.pt/Q2.pt/Q8.pt` 仅是 LATTICE2025 `16c32` 选取的配置文件，可作为 Nt=32 raw-field lead；它们不构成 joint spectrum、完整 Markov-chain coverage 或基态力 bridge。[LATTICE2025 文件说明](https://github.com/simon-pfahler/LATTICE2025)、[16^3×32 Zenodo record](https://zenodo.org/records/17494830)、[8^3×16 Zenodo record](https://zenodo.org/records/15018324)。

另查 DESY 的历史 Shared Lattices 目录：它列有 `16by39`、`24by39`、`16^3×24` 与 `16^3×32` 等 quenched 记录，并说明数据可能需联系原持有人获取；页面未列出本任务 C 所需 `16^4` calibration package，也没有给出匹配空间体积的 `N_t=16/32` source pair 或可直接读取的 raw-matrix receipt。[目录页面](https://www.desy.de/user/projects/Lattice/SharedData.html)。该目录年代久且仅是一个公开索引，不能证明其他机构 archive 不存在。

文字流：`Zenodo ens_004: 16^3×32, β=6.0 -> candidate Nt=32 raw configs -> ens_001: 8^3×16 fails same-spatial-volume match -> no matched raw 3×3 rows/joint coverage/force bridge -> retain only acquisition lead; F NOT_COMPUTED`；`DESY index -> listed geometries do not close C 16^4 or matched F pair -> possible holder follow-up, not a receipt`。未下载 755 MB/22.6 GB 归档、未联系持有人、未改变 planned/valid denominator；C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-06 Nt=16 几何 source lead：Chu–Schramm finite-temperature SU(3)

再查到 Chu 与 Schramm 的 finite-temperature quenched SU(3) 工作：论文报告固定 `β=6.0`、空间体积 `16^3`，改变 `N_t` 包括 16；`N_t=16` 使用 40 个 configurations，配置间隔为 300 lattice sweeps，并说明生成使用 Metropolis 算法。[原始论文](https://arxiv.org/abs/nucl-th/9412016) 的这些参数使它成为可能的 F-lane `N_t=16` 几何/抽样元数据线索，能够与已发现的 RQCD `16^3×32` lead 对照调查；但可见论文记录未给出逐配置 gauge-link bytes、ordered trajectory/configuration IDs、初态/RNG/拒绝事件、完整 action 与边界条件 manifest、checksum 或本任务的 `3×3` transfer-matrix entries。故目前不能确认两组的固定算符/空间理论匹配，也不能构造 `S_16`、path coverage 或 joint spectrum。该论文报告的拓扑与 screening observables不替代静态力矩阵；未把 40 计入 planned/valid 分母，未将 Metropolis 与 HMC 论文线索视作独立校准证明。

文字流：`paper metadata: Ns=16, Nt=16, β=6.0, 40 cfg / 300 sweeps -> possible F Nt=16 acquisition lead -> raw links/IDs/action+BC receipt/3×3 matrices absent -> compare provenance with RQCD Ns=16,Nt=32 package only after bytes arrive -> no matched source or coverage claim yet`。本轮未下载数据或联系作者；若要联系持有人取得 archive，需要数据持有人授权流程。C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-06 第二轮测试精简与 Wilson source 边界复核

删除 `tests/test_wilson_f_lane_joint_spectral_mbb_diagnostic.py` 和 `tests/test_wilson_f_lane_absolute_force_bootstrap.py`，共 2 个模块、8 个声明的 `test_*` 函数、143 行。第一份只验证已停止的三态 GLS 点态 q 上界 MBB pilot 和它的报告 builder；TODO 已记录 B=40/80 在近简并与 AR(1) 场景欠覆盖、small-overlap 高弃权，故不能进入 `spectral_q_bound_reader` 或 F gate。第二份只覆盖 B=39 极差区间、旧 synthetic bootstrap 重抽及 raw-snapshot roundtrip；该轮只有 6 个 outer panels，不能校准区间，且 `_validate_raw_snapshot` 的活动拒收路径仍由 `test_wilson_f_lane_two_sector_fit_candidate.py` 覆盖。只删测试，不删其诊断脚本、协议、报告、面板和哈希快照。

本轮未发现新的 C calibration 原始链或 F matched 矩阵包。公开 `16^4, β=6.0` 论文元数据仍不含 ordered gauge-link bytes/IDs/checksum；公开 `ens_004_selected` 仍只是 `16^3×32` 的 selected-for-ML link lead，未与目标 `N_t=16` 组成匹配生产 source，也不提供当前 reader 所需的 `3×3` transfer matrices。文本流：`no-go/仅 pilot MBB tests -> 删除重复测试模块 -> 保留 source 与历史结果 -> current reader tests unchanged -> calibration/matched matrices still NOT_COMPUTED`。未下载大归档、未运行测试、未读取 sealed data；C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。

测试精简删除 `test_existing_frozen_primary_archive_is_bound_to_its_input_hashes`：它把归档自身的 hash、区间和点值再次送回同一归档核验函数，独立内容只剩静态 manifest 摘要检查。保留同文件的 six-event alpha/索引/SU(3) 拒收；实际开发 shadow runner 仍以重算结果调用 archive comparison，生产 C reader 的同源 loop/coverage 回归也保留。未运行测试，C/F 的物理状态和全部分母不变。

### 2026-12-06 JLDG 官方目录复核

复核 [JLDG ensemble/configuration 官方目录](https://www.jldg.org/ildg-data/)：页面列出 7 个数据集，标明通过 QCDml/ILDG 搜索和 LFN 组织配置，并注明 ILDG VO/JLDG 访问方式；可见条目为 JLQCD、PACS/PACS-CS、CP-PACS/JLQCD 等 full-QCD 或改进作用量项目。目录当前未列出本合同要求的 quenched Wilson-plaquette `β=6.0,16^4` 独立 C 校准包，也未列出同 `16^3` 空间体积下匹配的 `N_t=16/32` F 谱矩阵包。故本轮官方目录 screen 新增可审索引证据，但候选 raw package 数仍为 0；这只约束该页面列出的七项，不证明其他 ILDG/机构存储全局没有匹配源。

文字流：`JLDG current list (7 entries, QCDml/ILDG index) → visible action/ensemble descriptions do not match frozen quenched Wilson-plaquette C or matched-Nt F contract → 0 compatible package located → no planned/valid denominator changes; C/F NOT_READY/UNCERTIFIED`。本轮只读页面、未下载配置或联系持有人，C/F 维持 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-06 新的 β=6.0、16⁴ C-lane 配置元数据线索

定向核读 [Boucaud et al. 的 quenched SU(3) ghost-propagator 论文](https://arxiv.org/pdf/hep-lat/0506031)：Table 2 列出 Wilson action、β=6.0、16⁴、1,000 configurations；§3.3 说明由 Cabibbo–Marinari heatbath 与 Creutz overrelaxation 组合生成，舍弃 10,000 次 lattice updates，并在 16⁴ 上每 100 sweeps 分析一次。[表格与生成段落](https://arxiv.org/pdf/hep-lat/0506031#page=8) 提供比纯发表 loop 点值更明确的候选 run 元数据。

这仍不是 C calibration source：本轮只找到论文及其派生 propagator 分析，没有取得逐配置 gauge-link bytes、ordered configuration/trajectory IDs、RNG/初态及 lineage、checksums，或本合同冻结 stout kernel 下的四角 loop rows 和 simultaneous positive-box coverage。论文没有证明该 run 与 D-development、选模或 confirmation lineage 独立；1,000 的统计数不能直接记作本任务 planned denominator。它也不是 F 的 matched Nt pair，因为只有 Nt=16 的元数据，没有同空间体积 Nt=32 的 matched 3×3 transfer matrices。

文字流程：`paper: quenched Wilson β=6.0, 16⁴, 1000 cfg + heatbath/overrelaxation metadata -> no raw links/IDs/lineage or frozen-stout four-loop rows -> C remains acquisition lead, not calibration receipt -> no Nt32 partner or 3×3 spectra -> F NOT_COMPUTED`。下一位 agent 可按论文/作者公开仓库追索其原始配置包；拿到之前保持 C/F `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。本轮未下载数据、未联系作者、未改分母或运行测试。

### 2026-12-06 测试瘦身后的 tracked inventory

静态清点当前 Git 索引：`tests/` 共 101 个文件，其中 `tests/test_wilson_f_lane_*.py` 余 12 个，分别覆盖 finite-T trace/non-identifiability、matched-matrix candidate、transfer-trace `q/h/x`、force bridge 与必要的谱/拒收合同。较早的“36→17”是那一轮清理后的历史计数；后续 no-go profile/max-T/bootstrap 清理后当前为 12。这个文件计数不是测试通过率。本轮未运行测试，也未删除 `source_snapshot` 中作为历史证据保存的测试副本。

文字诊断：`no-go/重复报告断言 -> 删除停用测试 -> 保留 no-go 脚本与图文记录 -> 当前 reader/physics-gate 测试仍在索引 -> 本轮未运行`。若将来重新启用已停用的替代 estimator，需在接入生产 reader 前恢复最小的数值与拒收用例。

### 2026-12-06 mac mini 精确路径复核

经已登记的 mac mini SSH alias 只执行目录存在性检查：`/data/jinchen/ensembles/S16T16` 不存在（`test -d` 返回 false）；没有遍历父目录或其他位置。这条 S16T16 候选路径不能供 C-lane 原始输入或 F-lane 的匹配 `N_t=16/32` 复 `3×3` 矩阵 intake；尤其不改变 F 的独立谱/热污染和正 `F_ref` 证明要求。此为单主机、单路径负结果，不表示其他 archive 不存在。诊断：`registered host reachable -> exact S16T16 root absent -> no C/F bytes read -> C/F NOT_READY/UNCERTIFIED; F GROUND_STATE_FORCE_UNCERTIFIED`；`physical_score=null`、sealed inputs closed 不变。本轮未运行测试。

### 2026-12-06 新 C-lane acquisition lead：Tucker–Stack 600 个 `16^4` 配置

[Tucker–Stack 的 arXiv 记录](https://arxiv.org/abs/hep-lat/0110165)报告在 `β=6.0` 的 `16^4` SU(3) 系综上 gauge-fix 600 个配置；文中报告按每配置一个 gauge copy 分析，并计算到 `R,T≤8` 的 Wilson loops。它提供了与 C lane `16^4/β=6.0` 几何相符的论文级候选，但公开记录没有给出 raw-link 下载、逐配置 IDs/checksums、updater/RNG/初态 lineage 或本项目冻结 stout 四角的行级结果；arXiv HTML 记录本身也未明确声明其为 quenched Wilson-plaquette 作用量。故它只是需要继续核明来源与许可的 acquisition lead，不是独立 calibration source、coverage receipt 或可计入的 planned denominator。`16^4` 亦不满足 F lane 固定的 `16^3` 空间体积 matched `N_t=16/32` 输入合同。

诊断流：`paper metadata: 600 × SU(3), β=6.0, 16^4 -> candidate geometry only -> action/source lineage/raw bytes/IDs/coverage absent -> no C denominator; F geometry mismatched`。本轮只核读公开论文记录，未下载数据、未联系作者、未读取 sealed split、未运行测试；C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`。后续若获得明确 archive pointer，仅先审许可、action、文件清单和 IDs，再决定是否允许 raw intake。

### 2026-12-06 官方 LDG QCDml catalogue 全量页筛查

沿 DESY [ILDG metadata index](https://hpc.desy.de/ildg/metadata_indices/) 的 LDG simple listing 入口，直接对只读 metadata catalogue `https://idefix-vm10.zeuthen.desy.de/ildg/mdc/query` 提交 `collection=ensemble` 查询。catalogue 返回 `total=305`；按 `limit=100` 分页读取 offset `0,100,200,300`，检查了全部 305 条 QCDml ensemble XML。以 gluon `beta=6.0` 且 geometry 为 `16×16×16×16` 或 `16×16×16×32` 筛选，命中 5 条，全部为 `mc://ldg/qcdsf/clover_nf2p1/...` 的 `16^3×32`、`numberOfFlavours=2`、`treelevelSymanzikGluonAction` 条目。没有命中 `16^4` 或 `16^3×16`，也没有 quenched Wilson-plaquette 的匹配 pair。JLDG 自己的[当前目录页](https://www.jldg.org/ildg-data/index.html)另列 7 组数据，页面说明均为 dynamical/full-QCD ensembles；这和此前的 JLDG screen 一致。

本筛查只读取 QCDml metadata，没有请求 configuration LFN payload 或下载 gauge files。诊断流：`official LDG MDC: 305 QCDml rows -> all four pages parsed -> 5 rows at β=6.0 + target-near geometries -> all Nf=2 Symanzik Nt=32 -> 0 exact C 16^4 or F Nt=16/32 Wilson-plaquette source -> no denominator change`。该结论限于本次 catalogue 的 305 条记录，不外推到非 ILDG archive、未登记存储或历史目录；C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。本轮未运行测试。

### 2026-12-06 历史共享配置目录线索

另查到 DESY 的[历史 shared-lattices 索引](https://www.desy.de/user/projects/Lattice/SharedData.html)，页面自述为曾在研究组间共享过的配置与数据清单，并提示资料“可能仍可用”。其 quenched 条目列有 β=6.0 的 `16^3×24`（100 configurations）和 `16^3×32`（149 configurations），但没有提供可直接获取的文件链接、配置 IDs、checksums 或当前持有人确认；页面标注最后更新于 1996 年。它是一个后续可追踪的 archive lead，不构成 C 的独立 calibration source，也不是 F 所需的 `N_t=16/32` matched source。即使日后取得 gauge links，仍须重放 action、geometry、trajectory lineage、kernel/source split，并实际生成 frozen C loop rows 或 F 的复 `3×3` matrices 与完整分母。

文字流：`historical index lists β=6.0 quenched Nt=24/32 configs -> no live payload/IDs/checksum and no Nt=16 partner -> source-authority and lineage unverified -> no planned-denominator change -> C/F remain NOT_READY/UNCERTIFIED`。本轮只读网页，没有联系持有人、下载或读取 configuration payload，也没有运行测试；F 仍 `GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-06 NERSC Gauge Connection 的当前公开入口核查

继续追查 β=6.0 quenched 配置线索时，旧 Gauge Connection 论文说明其历史服务曾提供 ensemble 搜索和批量下载；但 `qcd.nersc.gov` 在当前执行环境的 DNS 查询失败，无法访问旧 catalogue。NERSC 当前 [Science Gateway 页面](https://portal.nersc.gov/index.html)描述的公开共享 URL 是 `/cfs/DIRNAME/` 或 `/archive/home/projects/DIRNAME/www/`，依赖已知项目目录名；我检查的页面没有提供全局 QCD ensemble 浏览器。对 `portal.nersc.gov` 域名按 `β=6.0`、`16^4`、quenched gauge configuration 做的精确公开搜索没有返回匹配条目。这些结果说明目前没有可直接定位的数据 URL，不证明 HPSS 或非索引项目目录中没有数据。

后续可执行路线：取得公开项目的 `DIRNAME` 或现行 Gauge Connection catalogue URL 后，先仅读元数据，按 β、几何、作用量与目标 source role 筛选；只在找到精确 package pointer 且许可、split 与 lineage 通过审查后，才请求/读取 raw payload。NERSC 路径不替代独立 C calibration provenance，也不能单独给 F 提供 matched `N_t=16/32` 的 `3×3` matrices。诊断流：`historical NERSC catalogue lead -> legacy host DNS unavailable -> current gateway requires project DIRNAME -> no exact public URL indexed -> producer/package locator still missing -> no denominator change`。本轮没有认证、下载或读取任何 HPSS/QCD payload，也未联系数据持有人或运行测试；C/F 仍 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-06 Wilson F-lane：补充公开 Nt=16/32 配置档案线索

找到两份可以接续追索的公开来源说明，但还没有取得可用于本任务的输入字节。第一份 2002 年文章报告使用来自 NERSC Gauge Connection 的 220 个 quenched `16^3×32, β=6.0` 配置；其参考文献把 archive 指向旧 `qcd.nersc.gov`。这为 Nt=32 提供了精确的历史来源线索，不能证明现在仍可下载、配置 ID/校验和完整，或该组与其他 NERSC/LATTICE2025 文件是同一条链。[原文：quenched configurations and NERSC archive](https://cds.cern.ch/record/563295/files/0206026.pdf#page=5)

第二份有限温研究明确使用标准 Wilson gauge action，在 `β=6.0` 的 `16^3×N_t` 上包含 `N_t=16`，每个格点几何生成 100 个配置；该工作使用 Kogut–Susskind valence fermion，但这不改变其报告的 gauge action。[原文：action、几何与配置数](https://arxiv.org/abs/hep-lat/0311015) 这与 F-lane 所需的 `N_t=16` 几何及既有 `16^3×32` 候选在表面参数上相容，可作为分开构造 `S_16`、`S_32` 的 acquisition lead；但两篇文章并未证明两组配置的跨 `N_t` 物理匹配合同、共同源谱/算符定义或独立性。

**本轮 intake 结果：**旧 `qcd.nersc.gov` 仍未能解析；NERSC 当前 Science Gateway 只说明已知项目 `DIRNAME` 下的公开路径格式，没有提供可替代 Gauge Connection 的全局 QCD catalogue；对历史 Wayback CDX 的只读目录查询超时。[当前 NERSC 路径规则](https://portal.nersc.gov/index.html) 因而 raw links、ordered configuration IDs、checksums、action/边界条件 manifest、初态与 updater lineage、`3×3` 矩阵元素均为 `NOT_OBTAINED`。文献中的 220 与 100 只描述各自研究的配置数量，不计入本任务 planned denominator，也不形成 coverage、joint-spectrum、`q/h/x`、基态力 bridge 或正 `F_ref` 收据。

后续若由公开索引、项目 `DIRNAME` 或获准 owner package 提供具体 pointer，先只读取 ensemble metadata 与文件清单，核对 β、`16^3×N_t`、Wilson gauge action、边界条件、source role、独立 lineage、ordered IDs 和 checksums；通过 metadata/许可/来源审查后才按项目授权读取 raw links。若 Nt16 与 Nt32 只能从不同来源获取，可沿现有合同分别形成 `S_16`、`S_32`，并对 28 个谱格分配 `α_16,c+α_32,c≤.0125/28`，再与共同谱/热模型约束集求交；不能假定跨 Nt 独立或用表格聚合值替代逐块矩阵。每个 Nt 内需按真实 block ID 重算 `R=2,3,t=1…7` 的九个复矩元，并给出完整失败/弃权分母、联合 `q/h/x`、到基态力的 estimator bridge 与独立 review；缺任一项即保持 `NOT_COMPUTED/ABSTAIN`。

文字诊断：`literature metadata: Nt32 NERSC archive (220) + Nt16 Wilson-action paper (100) -> geometry lead only -> current catalogue/IDs/raw links unavailable -> no 3×3 rows, lineage, joint coverage, q/h/x, force bridge or positive F_ref -> C/F denominators unchanged`。本轮只读公开论文与网关说明，未下载、未解包或计算配置；C/F 仍为 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

**补充：核对 LATTICE2025 固定快照的实际文件清单。** 在 commit [`032520642d25c3570300168ee6312823b8934550`](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs) 下，仓库仅列出 `16c32/` 与 `8c16/`：`16c32/` 有 `Q0.pt/Q2.pt/Q4.pt/Q8.pt`（各 75,498,627 bytes），而本地诊断副本目前仅有 Q0/Q2/Q8；`8c16/` 的空间尺寸为 `8^3`，不是所需匹配的 `16^3×16` partner。故这个快照没有 `16^3×16` 文件；`Q4.pt` 是额外的单个 `N_t=32` 拓扑选样本，不能补成有序 Markov chain、覆盖收据或 F-lane 的 `N_t=16/32` 配对谱输入。文件清单见 [16c32](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs/16c32)、[8c16](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs/8c16)；缺少匹配 partner 的判断只针对该固定快照，不代表互联网上不存在其他来源。

文字诊断：`pinned source inventory: 16c32 Q0/Q2/Q4/Q8 + 8c16 (wrong spatial size) -> no 16^3x16 partner in this snapshot -> Q4 adds one selected Nt32 sample only -> no chain/coverage or F pair -> C/F denominators unchanged`。未下载或处理 Q4，因为它不满足任何当前开放门槛。

### 2026-12-06 Wilson `16^4` candidate 的论文 locator screen

对 [Boucaud et al. 原文 PDF](https://arxiv.org/pdf/hep-lat/0506031) 的抽取全文定向检索 `available`、`http`、`NERSC` 均无命中。Table 2 与 §3.3 仍给出 C-lane 候选所需的 quenched Wilson SU(3)、`beta=6.0, 16^4`、1000 configs、10,000 updates 热化及每 100 sweeps 取样 metadata；但这次只关闭“该论文正文是否直接含 archive locator”的检查，不证明外部 supplement、作者仓库或其它 archive 不存在。

不要重复检索该 PDF 正文。C 仍缺逐配置 links/IDs/checksums、与 confirmation 的独立 lineage、同一 stout kernel 下四角 loop rows、正均值联合 coverage 与 reviewer；1000 不能计入 calibration denominator。该论文只有 `N_t=16` gauge metadata，不含匹配 `N_t=32` 的 `3x3` matrices，故 F 仍缺 joint spectrum、q/h/x、force bridge 和正 `F_ref`。下一步只有找到具名公开 archive/supplement locator 或获准 package pointer 时才接续 intake；本轮不联系持有人、不下载数据。文字流：`16^4 beta6 paper -> no in-body data locator -> C remains metadata lead / F lacks matched Nt32 matrices -> no source or coverage denominator change -> C/F NOT_READY/UNCERTIFIED`。

### 2026-12-07 F-lane `N_t=16` 论文 locator 复核

[Doi et al., hep-lat/0311015](https://arxiv.org/abs/hep-lat/0311015) 明确报告 quenched SU(3)、标准 Wilson gauge action、`beta=6.0`、`16^3×N_t`（包括 `N_t=16`），每个几何 100 个 gauge configurations。这为已有的 `N_t=16` acquisition lead 补上精确出处；但该文使用 Kogut–Susskind valence fermions，讨论 condensates，未报告 F 合同要求的 Wilson-loop `3×3` 矩阵。全文检索 `archive`、`http`、`available`、`qcd.nersc` 均无命中；没有 raw links、配置 IDs/checksums 或 updater lineage，也未建立与任何 `N_t=32` ensemble 的跨几何匹配。

文字诊断：`Nt16 Wilson-gauge metadata (100) -> no archive locator/IDs -> no raw matrices or Nt32 match -> no joint spectrum, q/h/x, force bridge, positive F_ref or reviewer -> F remains uncertified`。100 只描述论文配置数，不计入 C/F planned denominator；不替代独立 C calibration source。若将来出现带 manifest 的 package，先审 geometry/action/lineage 和许可，再重放完整 `3×3` matrix contract。当前 C/F 保持 `NOT_READY/UNCERTIFIED`、F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed；本轮未下载或运行测试。

### 2026-12-07 DOE Data Explorer exact-source screen

前次 browser reader 未能打开 DOE Data Explorer 页面；本轮通过其公开搜索表单只读查询确认：`OSU-Q60a` 和 `16^3x16 beta 6.0 Wilson gauge` 精确查询为 0 条；`lattice QCD` 查询返回 C103 nucleon-correlation 数据与 OSTI Semantic Thesaurus；较宽的 `quenched gauge configurations` 查询返回 3 条，但只有 thesaurus 与两条非格点材料数据。因而这个 catalog 中没有可用的独立 C calibration package 或 F 所需 matched `N_t=16/32` matrix source。范围仅限 DOE Data Explorer 索引，不推断非索引 archive 不存在。

文字流：`DOE Data Explorer: exact OSU-Q60a/Nt16 queries=0 -> broad results unrelated -> no raw links, IDs or matched spectra -> C/F denominator unchanged`。C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。查询页：[OSU-Q60a](https://www.osti.gov/dataexplorer/search/semantic:OSU-Q60a/product-type:Dataset)、[Nt16 geometry/action](https://www.osti.gov/dataexplorer/search/semantic:16^3x16%20beta%206.0%20Wilson%20gauge)、[LQCD](https://www.osti.gov/dataexplorer/search/semantic:lattice%20QCD/product-type:Dataset)、[quenched configurations](https://www.osti.gov/dataexplorer/search/semantic:quenched%20gauge%20configurations/product-type:Dataset)。

### 2026-12-07 LATTICE2025 upstream freshness check

只读 GitHub API 核对该公开来源的当前 `main`：它仍指向 commit `032520642d25c3570300168ee6312823b8934550`（commit date `2025-11-08`），即前述 pinned inventory；`configs/16c32/` 仍只有 `Q0/Q2/Q4/Q8.pt`，`configs/8c16/` 仍只有 `Q0/Q1/Q2/Q3.pt`。因此本次复核没有发现上游新增的 `16^3×16` 配置，也没有发现可构成同空间体积 `N_t=16/32` 的 partner。这里只读目录名、Git blob metadata 和文件大小，没有读或下载 payload；selected `16c32` 文件也仍不是代表性 ordered chain 或独立 C calibration receipt。

文字流：`current main SHA equals pinned snapshot -> 16c32 selected files + 8c16 smaller-spatial files unchanged -> no matched 16^3 Nt16/32 source -> no C/F denominator or status change`。来源目录：[当前固定配置清单](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs)、[16c32](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs/16c32)、[8c16](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs/8c16)。C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed；本轮没有运行测试。

### 2026-12-07 Zenodo 17557835 source-role check

[Zenodo 17557835](https://zenodo.org/records/17557835) 页面说明该补充材料的 `interface_tension.zip` 为 8.0 GB，内容是纯 SU(N) `N=4,5,8,10,16`、`N_t=5,6,7,8` 的 confined/deconfined interface fluctuation spectra 与相应分析文件；另两个小包提供临界耦合与 plaquette 汇总。它不是本任务的 SU(3) Wilson-link configuration archive，也未提供冻结算符下的有限温 Wilson-loop 配对序列或 `3×3` transfer matrices，因此对 C 的独立 `16^4, beta=6` calibration 和 F 的匹配 `N_t=16/32` 谱输入均不适配。

文字诊断：`Zenodo record inspected -> SU(N≠3), Nt=5–8 interface observables -> target action/geometry/source-role mismatch -> no C/F denominator or coverage change`; 不下载 8.0 GB 文件，不从观测汇总倒造配置级矩阵。C/F 仍为 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-07 Historical Gauge Connection archive locator attempt

[Giusti et al.](https://arxiv.org/pdf/hep-lat/0108007#page=17) state that they used 54 quenched Wilson-action configurations at `β=6.0`, `16^3×32` and retrieved them from the NERSC “Gauge Connection” (`qcd.nersc.gov`). This confirms the historical provenance of the OSU_Q60a lead, not a current download location or raw-byte receipt. A bounded Wayback CDX lookup for `qcd.nersc.gov/*OSU_Q60a*` and the archived root both timed out at the 20-second request limit; the browser source tool also could not open the CDX/availability endpoints. These are access failures, not evidence that no snapshots exist. No archive payload was downloaded.

文字诊断：`published Gauge Connection pointer -> exact historical OSU_Q60a source lead -> current and Wayback locators unavailable in this run -> no manifest/raw bytes/ordered IDs/checksums -> no C calibration or F Nt32 denominator change`。若之后出现可访问的精确 archive URL 或 mirror，只核对 manifest、许可、configuration IDs、hash 与 lineage；在此之前此 lead 仍不能替代独立 C calibration 或 matched `Nt=16/32` 的 `3×3` 矩阵。C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-12-07 F bridge remainder 字段语义核对

复核当前 `force_summary_reader.py`、`force_budget.py` 与 `lane_contract_v2.json` 后，将 v7 reader 的实际代数和生产输入缺口分开记录。reader 从六个 fit branch/半径重算 $G_k=\sup|g_k-p_k|$ 的 outward force bound，再要求 summary 的 `model_truncation_bound` 至少不小于 $G_k$；同一个 scalar 随后与四角 $q/h/x$ 一起用于 $B_k=\sum_c(q_{kc}+h_{kc}+x_{kc})+M_k$，并进入 primary 的 1% remainder budget。若 producer 将该字段定义为覆盖所有**未由 q/h/x 支付**部分的聚合 remainder $M_k\ge G_k+D_k$，其中 $D_k$ 是额外 model/spectral remainder，则代数不重复扣减，且现有 1% cap 保守作用于整个聚合项。当前实现只检查 `M_k >= G_k`，并未从独立 source bytes 计算或验证 $D_k$；合同 JSON 又把 1% 项命名为 `spectral_model_truncation`。这是 v7 字段/receipt 语义缺口，不是已观察到的生产结果偏差。

后续实现应在版本化 schema/合同中明确两条互斥收件路径：

1. 分开捕获 fit/selector bridge $G_k$ 与额外 model remainder $D_k$，以外向算术形成 $M_k\ge G_k+D_k$，并把聚合 $M_k/F_{ref,L}\le1\%$ 作为同一非-q/h/x 系统项门；或
2. 直接提供同一 joint-$\Omega$ 上覆盖全部非-q/h/x remainder 的独立 signed/absolute bridge receipt，证明其与逐项 q/h/x 分解不重叠。

两路都保留 $q/h/x$ 对 $p_k-F_{0,k}$ 的逐角覆盖、28-cell alpha ledger 和独立 review；不得把直接的 $g_k-F_{0,k}$ 全桥再加到 q/h/x 上。schema 更新只需增加对应 source role、字段重算与两种负控，不扩大 synthetic stress-test 家族。若输入不能说明 $M_k$ 是否含 $D_k$，reader 必须拒绝 production promotion。

| 量 | 定义/当前来源 | 生产状态 |
|---|---|---|
| $G_k$ | v7 reader 从六分支 fit-minus-proxy hull 重算 $R=3-R=2$ 外包 | 结构可重算；coverage 未认证 |
| $D_k$ | 未由 q/h/x 覆盖的谱模型/遗漏项 remainder | 当前无独立字段/receipt，`NOT_COMPUTED` |
| $M_k$ | 非-q/h/x aggregate，需覆盖 $G_k+D_k$ | 当前 summary scalar 可与 $G_k$ 比较，不能证明包含 $D_k$ |
| $F_{ref,L}$ | $L_{pair}-\sum q/h/x-M_k$ 的两 kernel 最小值 | 生产矩阵/配对下界/共同覆盖均未到，`NOT_COMPUTED` |

文字诊断：`matched Nt16/32 matrices → joint Ω → q/h/x bounds for p−F0 → six-branch G for g−p + source-bound D → M≥G+D → paired L_pair−qhx−M → F_ref,L>0 → independent replay`。C calibration、F matched matrices、联合覆盖、$D_k$ 来源与独立审阅均未取得；保留三个开放项与 `NOT_READY/UNCERTIFIED`、`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`，sealed inputs closed。本轮只更新验收合同说明，未改 reader 或运行测试。

### 2026-12-07 F-lane 全桥与分项污染界的互斥记账说明

为消除旧段落中 `g−F0` 全桥与 `q/h/x` 分项同时出现时可能造成的重复扣减，固定如下可审计分解。对 kernel `k`，令 `p_k` 为冻结有限-$T$ 四角 proxy force，`g_k` 为冻结拟合得到的 force，`F_0` 为基态力；在同一个联合覆盖集 `Ω` 上分别形成：

- `P_k`: `q/h/x` 对 `p_k−F_0` 的 force-unit outward bound；
- `G_k`: 六个拟合分支给出的 `g_k−p_k` outward bridge bound；
- `D_k`: 尚未包含在 `G_k`、且不由 `q/h/x` 支付的额外 model/spectral remainder；
- `M_k`: 单一 reader 字段承载的全部非 `q/h/x` remainder，须证明 `M_k≥G_k+D_k`。

分项路线只扣一次：`B_k=P_k+M_k`、`L_k=L_pair−B_k`，并要求 `min_k L_k>0`。现有 v7 `force_summary_reader.py` 会从 fit-support 重算 `G_k` 并检查 `M_k≥G_k`，但尚不核算 `D_k` 的独立来源，也不能仅凭一个 scalar 证明 `M_k≥G_k+D_k`；故仅通过该检查不够 release。一个直接的 full bridge `H_k≥sup_Ω|g_k−F_0|` 在代数上可作互斥替代路线：若选择它，则 `B_k=H_k`，不得再把已包含的 `P_k` 或 `G_k` 叠加；但它还须在新版本合同中重新规定 28-cell alpha/系统预算如何整体支付。当前 v7 parser 与冻结预算没有 direct-full-bridge 路线，不能把 `H_k` 填进 `model_truncation_bound` 后再叠加 q/h/x，也不能将该理论选项当成已有可放行输入。

接收器应在版本化 schema 中明确路线枚举（`decomposed_qhx_plus_non_qhx_M` 或 `direct_full_bridge`）、字段来源及非重叠证明；缺 `D_k`、路径标记或 reviewer replay 时 fail closed。诊断表逐 kernel 列 `P_k | G_k | D_k | M_k | H_k(if direct) | selected route | L_pair | F_ref,L | planned/valid/failed/abstained | coverage alpha | reviewer`，未取得生产字节的量均写 `NOT_COMPUTED`。这只是把现有代数修正落实为互斥接收合同；C 独立 calibration source、F matched `N_t=16/32` 矩阵、joint `q/h/x` coverage 与污染来源仍未取得，C/F 继续 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。本轮未改 reader 或运行测试。

### 2026-12-07 F summary v8：source-bound 的额外 remainder $D_k$

将前述 v7 reader 语义缺口落实为 fail-closed schema 升级。summary 使用 `wilson-f-force-summary-input-v8-nonoverlap-model-remainder`；旧 v7 summary 被明确拒收，因为它没有独立来源的额外 remainder 字段。每个 kernel 的 `estimator_bridge` 现在同时列出 branch-derived $G_k$、exact rational $D_k$、remainder receipt/proof SHA-256 和 bridge claim。新增 receipt 把 `split_id`、force units、GEVP fit-support hash、matched-matrix receipt hash、排除 fit-minus-proxy 与 q/h/x 的 scope、两个 kernel 的 $D_k$ 及 proof hash 绑定起来；review v4 必须逐字节绑定该 receipt、proof 与桥接 claim。reader 从捕获 bytes 重算两个 SHA-256，并用有理数加法及 outward binary64 conversion 检查 `M_k ≥ G_k + D_k`；仅有 `M_k ≥ G_k` 不再满足入口条件。

**文字诊断流：**

```text
six F route snapshots
  -> identical v8 summary + six-branch fit/support bytes
  -> exact branch hulls -> outward G_k
  -> matched remainder receipt + proof bytes -> exact D_k
  -> outward M_k >= G_k + D_k for both kernels
  -> unchanged q/h/x corners + paired L_pair bridge + 28-cell budget
  -> structural review replay only; physical_score remains null
```

**本地合成验证：** estimator-bridge 源文件分母 `13/13/0/0`，含 matched `N_t=16/32` 矩阵、frozen plan、两份 coverage receipt/proof、remainder receipt/proof 与独立 review 收据。合成 receipt 的两个 $D_k$ 均为 `1/1000`，reader 重算 $G_k\approx0.008$ 与 $M_k\ge G_k+D_k\approx0.009$；当 `M_k=0.008` 时两个 kernel 均拒收。v7 summary 拒收也有直接回归例。运行 `python -m pytest -q tests/test_wilson_evidence_adapter.py --tb=short`：`37 passed`；连同 `test_wilson_lane_contract.py`、`test_wilson_force_budget.py`、`test_wilson_spectral_q_bound_reader.py` 共 `105 passed`。同一测试模块中的 C source-byte gate 收据计数同步核为 11 个必需 source keys；C snapshot reader 的局部输入分母仍为 10，二者是不同层级，不能混写。

这只证明 schema、hash 闭环、区间加法和拒收路径在合成输入上可重放；proof 文件内容没有由 reader 形式化验证，reviewer/owner 身份、remainder theorem、联合覆盖和输入授权仍未认证。故生产 $D_k$ 依旧 `NOT_COMPUTED`，没有实际谱矩阵时不得填数或沿用夹具值；C/F 仍 `NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**后续给接手 agent 的工作：**先拿到获准且不可变的 matched `N_t=16/32` 矩阵 package 与具名 remainder proof，再在独立 review 中逐 kernel 从原始矩阵重建 $G_k$、由 proof 证明 $D_k$ 的 force-unit 上界与 q/h/x 不重叠，核验同一覆盖事件及 28-cell alpha 预算；同时以真实 paired blocks 重放 $L_{pair}$ 和正 $F_{ref,L}$。如果来源或证明缺失，保持 `ABSTAIN` 并报告缺项分母，不以 synthetic 收据推进 release。建议诊断表：`kernel | P_k | G_k | D_k | M_k | L_pair | F_ref,L | planned/valid/failed/abstained | alpha | independent reviewer | status`，每个未实测格写 `NOT_COMPUTED`。

### 2026-12-07 C/F 双 lane 固定 fixture 端到端 reader 演练

运行 `tasks/wilson_loop/synthetic_lanes_e2e_20261207_v1/run_pipeline.py`，复用 `tests/test_wilson_evidence_adapter.py` 中已有 C Creutz 与 F force-summary/matched-matrix fixture，并直接调用 `apply_wilson_creutz_snapshot_gate`、`apply_wilson_force_snapshot_gate` 和 force-summary snapshot reader。原始 fixture、source hashes、manifest、reader outputs、artifact hashes、摘要和图保存在新目录；分类为 `SYNTHETIC / NOT PRODUCTION`。未访问 sealed、validation 或 holdout 输入。

**C：有限-$T$ Creutz lane。**保持冻结的 `R=2,T=5` selected stout estimand，单位为 dimensionless。Reader 从不可变 loop bytes 对 12 个固定 synthetic configuration IDs 重算 bootstrap；来源文件 `10/10/0/0`、configuration `12/12/0/0`、planned bootstrap draws `30000/30000/0/0`（block length `2,5,10` 各 10,000；seed base `20261125`，seed=`base+block_length`）。重算 hull 为 `[0.06453850432616155, 0.06453853794898105]`，halfwidth `1.68114e-8`，状态 `ARRAY_REDUCED_NOT_CERTIFIED`；外层 evidence gate 为 `DRAFT_PENDING_TASK_VALIDATION`。合成 mean-box / coverage / reviewer claims 未认证，不能将此区间解释为生产 coverage 或物理结果。

**F：绝对基态静态力 lane。**六个 route-bound summary `6/6/0/0`，共享 summary bundle `1/1/0/0`，estimator-bridge 来源 `13/13/0/0`；匹配矩阵声明为 `3×3`、同一空间几何与算符顺序，`N_t=16` 和 `N_t=32` 各自计划/有效配置 `8/8/0/0`（ID 分开，不把 topology-selected sample 当链覆盖）。q-support reader `8/8`、force q-corner reconciliation `8/8`，summary 声明 28 个误差系统格。reader 传播四角 q/h/x 与非 q/h/x remainder，合成参考力下界为 `0.931`（`a_s*a_t*F`），状态 `COMPUTED_FROM_DECLARED_BOUNDS_NOT_COVERAGE_CERTIFIED`；门状态为 `DRAFT_PENDING_TASK_VALIDATION`、`certified=false`、`physical_score=null`。F receipt 中六组每组 10,000 的 force/reference draw 分母只是 fixture 声明值，reader 没有在此重生成这些生产 draws；矩阵 payload 是全零占位，两个 `N_t` coverage joint claim 也未认证。因此正数只验证代数传播和 gate 接线，不是物理正下界。

**失败负控。**沿用同一个已捕获的 F source bundle，只在 reader 输入映射中把六个 route 之一（`force_interval`）设为不可用，reader 返回 `ABSTAIN_F_SUMMARY_SOURCE`，保留分母 `planned/valid/failed/abstained=6/5/0/1`，没有把五路当成完整 summary。这样复用 source bytes，只保存一份输入；负控和两个 lane 的执行流见下图与 `summary.json`。

![Wilson C/F lane denominators and missing-route negative control](synthetic_lanes_e2e_20261207_v1/lane_denominators.png)

|验收项|本轮状态|证据与未完成部分|
|---|---|---|
|C immutable source reader、Creutz reducer、精度摘要 reconciliation|**SYNTHETIC_PIPELINE_ONLY**|固定 fixture 的来源、configuration、draw 完整分母与重算 interval 已保存；真实 calibration bytes、链独立性、同时 coverage 与外审仍缺|
|F route reader、Nt=16/32 矩阵合同、q/h/x 与正参考力传播|**SYNTHETIC_PIPELINE_ONLY**|匹配矩阵 fixture 和 declared-bound bridge 可重放；矩阵谱输入、draws、联合 coverage、污染界及正 `F_ref` 的生产证明未提供|
|缺失 route 负控及失败分母|**SYNTHETIC_PIPELINE_ONLY**|`ABSTAIN_F_SUMMARY_SOURCE` 且 `6/5/0/1`，证明缺 route fail closed|
|独立 C calibration、真实 chain/coverage 和 review|**PRODUCTION_INPUT_REQUIRED**|尚无同目标律、独立来源的配置级 loop rows、ancestry/initialization/RNG 和有 coverage 的 positive-mean box|
|匹配 `N_t=16/32` 的生产 `3×3` 谱 package、联合 q/h/x、`L_pair`/污染界与正 `F_ref`|**PRODUCTION_INPUT_REQUIRED**|尚无受信原始矩阵、planned IDs、来源定理/失败处理、有限-$T$ 到基态 bridge 与独立审阅|

图中文字流：`C frozen contract -> immutable loop snapshot -> 12 paired configurations -> recomputed finite-T interval -> draft only`；`F six routes + matched Nt16/Nt32 matrix receipt -> q reader -> q/h/x + M budget -> paired identity/stout reference bridge -> draft only`；`missing F route -> planned 6 / valid 5 / abstained 1 -> fail closed`。C/F 仍是分开的 estimand lanes；本轮未关闭生产 gate。后续只需在出现受信 producer/package 时把其原始 bytes、完整 planned IDs 和对应 receipts 接入现有 readers，再重放同一诊断表；在此之前三项生产输入保持 `PRODUCTION_INPUT_REQUIRED`。

本轮验证：`PYTHONPATH=. python -m pytest -q tests/test_wilson_evidence_adapter.py tests/test_wilson_f_lane_two_sector_fit_candidate.py tests/test_optimize_d04_raw_reference.py tests/test_optimize_d06_bounded_block_risk.py tests/test_optimize_d06_failure_penalty.py tests/test_optimize_d11_operator_contract_audit.py`，`91 passed in 113.85s`。Wilson `run_pipeline.py` 的 fresh temporary-output replay、完整 manifest source/input/artifact hashes 核验通过；图已人工查看。更新本节后，PR6 `git diff --check` 通过。


### 2026-12-07 公开纯规范场 ensemble 的 C/F acquisition lead

本轮核读 Nakamura 与 Schierholz 的 arXiv:2106.11369v4 HTML，source 与 artifact hashes、检索字段和按 lane 分开的分母见 [locator report](public_ensemble_locator_20261207_v1/README.md)。论文报告纯 SU(3) Yang–Mills、Wilson plaquette、beta=6.0，几何 16^4/24^4/32^4，且 16^4 有 4000 个配置。这只让 16^4 成为 C finite-T Creutz 的 gauge-side acquisition lead；没有 raw link bytes、ordered IDs/trajectory clock、frozen-stout 四角 loop rows、独立 calibration lineage、正均值盒或 MBB coverage receipt，4000 不计入 C 分母。F 需要同空间体积匹配的 Nt=16/32 package；文中 16^4 与 32^4 的空间体积不同，且无复 3x3 transfer-trace matrices、联合 q/h/x、estimator bridge、正 F_ref 下界或独立 review，故不形成 F 来源。

文章 HTML 正文对 archive、available、Zenodo、NERSC、data repository、configuration file、access to data 和 supplement 的查询无命中。该 screen 仅限这篇文章，不声称全网无 archive。metadata screen 分母为 1/1/0/0；candidate payload intake 为 1/0/0/1，该 abstain 仅表示文章没有 raw-package locator/payload，不是生产 block。文字流：paper metadata -> C exact gauge-side lead / F matched pair absent -> no raw links, loop rows or matrices -> no coverage and bridge receipts -> intake abstains。没有下载 gauge payload 或联系数据持有人，未访问 sealed/validation/holdout。公开 locator screen 步骤标 COMPLETE；C calibration 与 F spectral production gates 仍 PRODUCTION_INPUT_REQUIRED。C 的有限-T Creutz 和 F 的绝对基态静态力 estimand 均保持冻结；两 lane 继续 NOT_READY/UNCERTIFIED，F=GROUND_STATE_FORCE_UNCERTIFIED，physical_score=null。


#### 同一 4000-config 来源 lead 的早期文献交叉核对

2023 paper 引用 Nakamura 与 Schierholz 的 [2019 Lattice proceedings, arXiv:1912.03941](https://arxiv.org/html/1912.03941)，并说明 16^4/24^4 较小体积的早期结果发表于该文。2019 文本同样报告 SU(3) Yang–Mills、Wilson plaquette、beta=6.0、16^4、4000 configs，并称其为 uncorrelated。将两篇论文作为一个相关的 4000-config metadata lead 记账，不按篇数叠加为 8000，也不把它们当作独立 calibration source；具体成员是否完全相同尚未由 IDs/bytes 证明。该文的 arXiv HTML source hash 与 locator 查询记录见同一 [locator report](public_ensemble_locator_20261207_v1/README.md)。

2019 文本对 archive、available、Zenodo、NERSC、data repository、configuration file、access to data 和 supplement 的正文检索均无命中。“uncorrelated”是论文描述，不是 ordered configuration IDs/trajectory clock、frozen-stout 四角 loop means、positive-mean box 或 C MBB coverage receipt；因此 C 不入 calibration denominator，F 也无 matched Nt=16/32 matrices。文字流：2019/2023 related papers -> one reported 4000-config candidate -> no raw links/IDs/loop rows/coverage -> no C calibration or F matrix intake -> abstain；C/F 均保持 NOT_READY/UNCERTIFIED，F=GROUND_STATE_FORCE_UNCERTIFIED，physical_score=null。


### 2026-12-07 WHOT-QCD S16T16 source screen: C lead, no F pair

See the [shared Optimize/Wilson source-screen report](../optimize_gaussian/public_whotqcd_s16t16_lead_20261207_v1/README.md). The public-document screen is `COMPLETE` for one metadata candidate: SU(3), standard plaquette, beta=6.0, `Ns=16`, `Nt=16`, with `350k conf.` reported in a YITP slide. The paper and slides are related descriptions of one candidate; their counts are not additive. No raw links, member IDs, ordered chain, licence, or loop measurements were located. The JLDG result is index-scoped and does not establish global absence.

For C, this is an acquisition lead to assess only if the underlying raw source becomes available; it does not supply independent chain lineage or the selected finite-T Creutz `spatial_stout_rho0.10_n5` four-loop rows, precision/coverage receipt, or review. For F, the lead has an Nt=16 metadata row but no matched isotropic beta=6.0, Ns=16, Nt=32 partner in this source set. It supplies no matched `3x3` spectra, joint `q/h/x` coverage, estimator bridge to absolute ground-state static force, source-bound contamination bound, positive `F_ref` lower bound, or independent review.

Diagnostic flow: `paper + slide -> one S16T16 candidate (not two chains) -> raw package intake 1/0/0/1 -> C loop/calibration evidence absent; F Nt32 partner absent -> retain separate finite-T Creutz and absolute ground-state-force lanes -> C/F stay NOT_READY/UNCERTIFIED`. The source report's production denominators remain unchanged; `350k` is not counted as sampled configurations. Do not use topology-selected configuration files as chain-coverage evidence, and keep sealed/validation/holdout data closed.
