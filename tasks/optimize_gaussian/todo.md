# Optimize Gaussian 验收与待交付证据

## 当前状态与验收合同（2026-12-07，唯一有效）

**D04/D06/D11 均为 `NOT_READY/UNCERTIFIED`，`physical_score=null`。** 下列各项列出收到获准生产包后可执行的判断。当前缺同源生产 operands、真实依赖与覆盖依据、实际 dispatch 的算术收据和独立审阅。封存数据保持关闭。已冻结的比较和成本规则见[研究合同](research_contract_v1.json)。2026-12-07 对 [JLDG 官方 ensemble/configuration 索引](https://www.jldg.org/ildg-data/index.html) 的复核未找到可提供本任务同源 D04 candidate-blind E-reference 或 D06 `C/A/f0`、paired IDs 的条目；Wilson TODO 的 JLDG/API 查询亦记录了 action/flavor/geometry 不匹配。该结果只限定已查索引，不证明其他 archive 不存在。

**补充来源筛查（TIFR）。** [纯规范页面](https://theory.tifr.res.in/~sgupta/ilgti/physics/0flav.php)列的是热临界耦合 metadata；其[可申请配置清单](https://theory.tifr.res.in/~sgupta/ilgti/physics/configs.php)当前可见项为 $N_f=2,N_t=4$ staggered ensembles。没有本任务所需的 candidate-blind E/reference PP/A4P raw slice，也没有同根 D06 `C/A/f0`、paired block IDs、solver events 或 failure authority。页面说明配置可申请，但本轮未联系持有人；这仅限定公开列出的目录，不能证明其他 archive 或未列数据不存在。文字流：`TIFR visible catalog -> no matching raw operands/events -> D04/D06 roots remain NOT_COMPUTED -> D11 runtime evidence still separate`。

### 2026-12-06 Kunshan DCU runtime preflight

Slurm job `130296176` 在 `kshdnormal` 请求一个 `dcu:Hygon`，分配到 `b13r3n02` 并以 `ExitCode=0:0` 完成（1:11）。加载 `apps/PyTorch/1.10/dtk-22.04-py37` 后观测到 PyTorch `1.10.0a0+git450cdd1-dtk22.04`、HIP `4.3.22224-5368911`、`torch.cuda.is_available()=True`、设备名 `66a1`。

同一 module 的 follow-up job `130296610` 用 `importlib.util.find_spec` 检查 `cupy` 与 `cupy_backends` 均为 `None`，当前 module 列表也没有 CuPy module。仓库 `features._lib` 只将 CuPy 数组分派到 CuPy；非 CuPy 输入走 NumPy 路径，因此 `torch.cuda` 可见设备并不能执行当前 Optimize GPU 分支。使用该节点跑任务 kernel 前，需先加载兼容的 CuPy/ROCm 环境或提供经审阅的 backend adapter，再取得实际 dispatch 和算术 proof。

该 preflight 只证明排队、PyTorch module 和单 DCU 可用；没有加载 Arena 算子或生产数据，不覆盖 D11 的实际 dispatch/舍入/DAG 证明，也不改变 D04/D06/D11 状态。文字流：`scheduler allocates Hygon DCU -> ROCm-backed PyTorch sees device -> CuPy backend absent -> no task kernel/source loaded -> runtime proof still NOT_COMPUTED`。

### 2026-12-06 D11 v7：冻结输出零值 ABI

当前精确配套 schema 为 runtime receipt v7（`optimize-d11-runtime-arithmetic-receipt-v7`）、scaled-output representation v3、RHS layout v2 与 runtime review v2。它取代此前 v6 草案和历史文段中的 `v4 shared-exponent ABI` 简称；intake 必须按上述四个 schema ID 读取，不以历史简称匹配。v6 对输出零符号只要求“由指令/DAG 决定”，没有把具体字节策略冻结；因此不接受 v6 收据。v7 要求输出 mantissa 每个数值为零的实分量在 pair 序列化前规范为 `+0`，消费者保留 `(mantissa, exponent)` 原样；实际 DAG proof 必须包含该规范化步骤并绑定消费者 ABI；review v2 的必审范围显式加入 pair 序列化与消费者 ABI。精确有理数 reader 只能重放申报误差，生产 dispatch、零规范化、SU(3) bridge 和独立 review 仍未认证。

**2026-12-06 q 源数组窄化修复：**D06 snapshot reader 现在要求每个 q 源值都能无损转换成 binary64；浮点输入须逐元素 round-trip 回原 dtype 相等，整数输入须精确可表示。失败时输出 `ABSTAIN_Q_NUMERIC_CONVERSION` 并保留全计划 block 分母。回归使用 `2^53+1` 整数诱发原先的窄化，拒收与正常 2,000-block 路径各通过一项定点测试。此处只保证 reader 不改变已捕获值；仍须另交 producer-side 求解/拟合/归约误差外包，不能把精确 cast 当作 enclosure provenance。

**2026-12-06 测试精简：**移除早期一维共同 $f_0$ 示例的 3 个固定面板测试（`test_optimize_d06_reference_f0_sensitivity.py`）；该 screen 只支持历史图示，不是 source-bound gate，后续四时联合 $f_0$ 外盒、分母、失败处理和正区间检查由 `test_optimize_d06_reference_f0_robust.py` 与 `test_optimize_d06_reference_f0_union.py` 覆盖。另移除两项只匹配 README 固定短语的断言；结构化分母、数值端点、artifact hash 和图片存在性仍由同一报告测试检查。旧脚本与图文报告保留作历史诊断，早期测试数量只代表当时的运行记录，本轮未运行测试。

### 2026-12-06 Astra 理论边界与最小 intake

理论合同已足够确定；D04/D06/D11 仍缺生产源和独立 review，不能用 synthetic values 代填。下一执行者按以下字段接收获准开放包，输出文本表 `root | split | block_id | arm | time | C/A/f0 source slice + outward box | terminal authority | paired denominator | dependency/coverage | arithmetic/reviewer`；任一缺项保留首缺原因并弃权，不再新增同族面板或测试。

- **D04/D06 operands 与分母：**固定 candidate-blind E-reference、训练/调参产物和 preflight root；按完整 planned IDs 左连接 learned-W、同预算 SLSQP、degree-4 Chebyshev。每个 complete `(root,split,block,arm,t)` 从同一 source snapshot 给出 `C/A/f0` 原始字节范围、轴/单位/端序、求解/拟合/归约/舍入误差 provenance 和外向端点。共同 `f0` 在所有臂/块/时刻及允许质量域中取同一成员；要求 `A_L>0,f0_L>0`。只有独立 solver-event authority 可把失败记成 `[1,1]` 并保留在 planned 分母；unresolved、缺臂或来源不明失败不得移除。两项原 risk-ratio 各自受控后，bounded block-risk 按既定 `.010` reference、`.001` path-TV、三个 `.013` 单侧尾结算；三项下界均正才通过该路线。**当前 reader 边界：**`source_reader.py` 将 cost ledger 中所有 `failed` 标签保留为 unresolved，并以 `failure_authority_authenticated=False` 弃权；生产入口尚无独立 solver-event authority 的 adapter。数学 reducer 可处理已认证的 `[1,1]` 失败端点，但目前不能由 cost ledger 标签触发该路径。
- **数值 enclosure 的线性求解特例：**若某个 observable 确由线性系统 $Mx=b$ 定义，可随同一 root 保存 $M,b,\hat x$ 字节及向外残差 $r\ge\|b-M\hat x\|_2$。若在所有允许输入上证明 $\sigma_{min}(M)\ge s>0$，则 $\|x-\hat x\|_2\le r/s$；$M,b$ 的输入不确定性须纳入 $r$ 或纳入该统一奇异值下界。此式不适用于未经证明的非线性拟合/SLSQP 最优性；那些步骤须给自己的 validated root、KKT 或误差界，拟合与归约误差不可并进求解残差而不留 provenance。

- **依赖与覆盖：**收据必须绑定生成上述 paired rows 的实际链、训练冻结时点、完整采样计划和真实抽样律；附 dependency graph/着色联合独立证明或适用的 mixing/pseudo-gap 与 initial-TV，并逐项给 alpha 和有限计划偏移账。block ID 排列、样本自相关和有效样本数不能替代该证明。TV 两端必须定义在同一状态编码与目标律上：有限精度 sampler 的有限支持离散律与无原子的连续高斯目标律在原始状态空间相互奇异，二者原始 TV 为 1，不能把它记作小初态误差；应先覆盖实际 sampler law，再给有界风险到连续目标均值的 source-bound 量化/算子桥。路径 TV 的逐步耦合上界仅在共同编码下、对每个可达共同历史有条件转移界时成立，不能由 block IDs 推出。
**bounded-risk 的 estimand 标签。** 已接受的 bounded block-risk 是有界分数总体均值这个独立 estimand；生产报告按实际 encoded algorithm-law 定义，不得静默称作连续精确算法的风险。只有未来确需报告 latter 时，才另交预注册的两律 coupling：每臂成败不一致概率上界 \(p_a\)，双方成功时四时点平均 \(|q_{enc}-q_{phys}|\) 条件均值界 \(d_a\)，以及共同 \(f_0\) 和失败配对来源。因 \(\phi(q)=\min\{(q-1)^2,1\}\in[0,1]\) 且全域 2-Lipschitz，可用
\[
\Delta_a=\min\{1,\ p_a+\min(1,2d_a)\}
\]
外包 \( |R_{enc,a}-R_{phys,a}| \)。只有在同一覆盖账本支付该 coupling 后，才从 \(W\) 下界扣 \(\Delta_W\)，并从 comparator contrast 下界扣 \(\Delta_c+(10/9)\Delta_W\)；unresolved solver rows 仍整项弃权。此桥不改变当前 bounded-risk estimand 或任一 gate。

- **D11 任意有限 encoded RHS：**统一声明只接受 source-bound layout 与 v7 shared-exponent pair ABI；“任意”限定为固定 source-bound shape/dtype/layout 下的全部有限 binary64 分量，而不是任意数组形状。实际 producer 必须绑定 learned-W 与 degree-4 各自的 dispatch/编译物、输入有序轴和 strides、endianness/packing、FTZ/DAZ、每个 primitive 的舍入模式及 FMA/reassociation/reduction 路径、逐 DAG 节点 range/local-error/parent-gain、输出 mantissa/exponent ABI 和消费者。proof bundle 与 review 必须覆盖 pair reader 的源字节及 consumer ABI；消费者可原样转发 pair，不得静默物化成普通 complex128、截断指数或重归一化。若 consumer 后续做数值运算或物化，须把其指令、范围与舍入作为 DAG 后续节点一并证明；实际 operator 放大导致 mantissa 溢出时该声明失败。用同 root 的 outward e_DAG,η,M_O 重放 $E_s=e_{DAG}+\eta\sqrt{N_c}+M_O\delta_s$，原 RHS 单位界为 $2^eE_s$；分支证明须穷尽所有可达 runtime/compiler/ISA 路径，任何未覆盖 dispatch、中间溢出或 ABI/layout 不合即 ABSTAIN_RUNTIME_CONTRACT。exact-rational CPU oracle 只核算已编码有限维算术，不能认证实际 dispatch 或 SU(3) 到物理算子的桥。v7 冻结输入零符号保留、L2 中 +0/-0 等价性，以及输出 mantissa 的每个零值分量在序列化前规范为 +0、消费者原样保留 mantissa/exponent。全零 RHS 的共享指数固定为 0。

**D11 执行图与非确定性审核子合同。** runtime receipt 与 proof bundle 除绑定 binary、kernel、compiler flags、runtime config 和 architecture 外，还须保存实际 host launch/dispatch trace、stream/event 依赖及输出读取前的完成同步收据。对由 shape、alignment、aliasing、architecture 或数据值触发的动态 dispatch，必须枚举全部可达分支并各自给出 DAG/range/error 证明，或证明一个对分支统一有效的外包。若 reduction 顺序不确定，证明须覆盖所有允许的归约树/调度次序的最坏舍入界；否则在 receipt 中 pin determinism mode、归约树与同步方式。仅绑定 kernel 文件 hash 不证明异步写已完成，也不证明运行时只走已审分支；任一可达分支或 interleaving 未覆盖即 ABSTAIN_RUNTIME_CONTRACT。这些执行元数据是 D11 现有 proof/review bundle 的必需输入，不新增独立测试族。

**D11 runtime 地址审核子合同。** 对当前非负 byte-stride affine layout，令元素宽度 $w=8$ bytes（float64）或 $16$ bytes（complex128），有序 shape 为 $n_j$、byte strides 为 $s_j$、相对 allocation 的 offset 为 $o$。对每个非空数组，必须从真实 field header 和 allocation receipt 验证 $0\le o$ 且 $o+w+\sum_j(n_j-1)s_j\le allocation\_nbytes$；每个 $(n_j-1)s_j$、累计加法、base-plus-offset 与最终地址均须在实际地址整数/指针类型范围内无溢出，并满足 producer 声明的 dtype/kernel 对齐。若 layout 使用 checkerboard、parity、tile、批 RHS 或重排，按实际 index map 逐分支证明地址范围与预期别名/互异关系，不把它折算成未验证的 affine 轴。layout digest 只绑定声明字段，不证明 allocation、header 或机器指令；任一范围、溢出、对齐或映射条件缺证即 `ABSTAIN_RUNTIME_CONTRACT`。这项加入独立 reviewer 的现有字节清单，不新增 schema 或测试。

最低诊断是上述逐行表加流程 `pinned reference/training → same-root operands → paired planned-ID ledger → outward numerical boxes → dependency/coverage α → risk-ratio + bounded-risk → decision`；D11 另给逐节点误差表。来源未到时所有数值栏写 `NOT_COMPUTED`，生产状态保持 `NOT_READY/UNCERTIFIED`。

**D11 相对输入范数误差的解析推论（2026-12-06 Astra 复核）。** 对任意非零声明输入，`frexp(max_component)` 选出的共享指数使精确缩放向量 $u=2^{-e}x$ 至少有一个实分量的绝对值落在 $[1/2,1)$，故 $\|u\|_2\ge1/2$。若上述完整分支证明已给出 pair mantissa 空间的统一绝对误差 $B$（包括 DAG、算子桥和输入缩放项），则不物化可能溢出的 $2^e$ 也可得 $\|\widehat{Tx}-Tx\|_2/\|x\|_2\le2B$。该量是相对输入范数误差，不是除以 $\|Tx\|_2$ 的输出相对误差；后者还需 $\sigma_{\min}(T)>0$ 或已覆盖方向的正增益下界。$x=0$ 的相对量未定义，应另验绝对误差/精确零编码。此推论不替代真实 dispatch、浮点状态及 pair ABI 的证明。

### 生产结果的交叉核验（待 producer 提供）

- **D04/D06。** 由 preflight 的有序 block IDs 建主表，逐臂列 planned、complete、authenticated failure、unresolved，并标出第一个不能配对的 ID。对每个 complete 行，从同一源的字节范围重放 $C,A,f_0$ 外包，记录各端点来自哪项求解、拟合或归约误差，及哪个共享 $f_0$ 域决定两项 comparator 各自的最坏下界。失败行计入各自计划分母。依赖/coverage 收据须指向生成这些行的实际路径与冻结的训练过程，并给出可核算的联合错误率支出。
- **D11。** 对 learned-smear、degree-4 的实际 dispatch 分别列出输入布局、编译产物、浮点模式、逐节点范围与误差证明。从混合 normal/subnormal、零到最大有限 RHS 的整个声明域，证明共享指数缩放、mantissa 运算及消费者读取的指数一致；分别列出以 mantissa 单位和原 RHS 单位表示的外向绝对误差界。证明的 dispatch、输出编码或消费者布局有一项与实际产物不符，即记录该不符项并维持 `ABSTAIN_RUNTIME_CONTRACT`。

**Astra 复核后的执行选择。** D06 现有路线已足够：对同一 C/A/f0 source 与配对 planned IDs 形成风险外包，并保留真实失败分母、依赖/coverage receipt 与两项 comparator；增加合成面板不能替代这些来源收据。D11 的 exact-rational CPU oracle 可把任意有限 binary64 RHS 解码为有理数，并精确重放固定的已编码有限维算子；这是统一算术参考，不是普通 binary64/GPU dispatch 的误差证明，也不消除 encoded operator 到 physical target 的算子桥。当前 reader 已把全幅 receipt 升为 v7，绑定完整 layout digest 并显式冻结 signed-zero 语义；open items 仍是实际 producer/reviewer intake，不再重复扩张同族测试。

### 2026-12-05 理论合同核对与可闭合边界

**D04/D06 的估计量、比较及弃权规则已固定；余项是生产证据。** 每个 `(preflight_root, split, block_id, arm, time)` 必须从同一不可变 source snapshot 导出 `C/A/f0` 原始字节范围、轴/单位、求解/拟合/归约误差界和数值端点；三臂按完整 planned block IDs 左连接。可认证的 solver failure 编码 `[1,1]` 并留在失败分母；任何 unresolved、缺臂或无法证明的 failure 都不能从分母删除。共同 `f0` 的每个允许值必须贯穿所有臂与 block；`A_L>0`、`f0_L>0` 后才可传播 score。依赖/coverage receipt 必须对应实际 score 生成律及冻结训练/调参过程，并完整支付 D04 reference、路径 TV 和比较族的 α 账本。合成结果不能填充生产 operands 或覆盖证明。

**D11 全部有限 binary64 输入的合同与 CPU oracle。** 普通 complex128 输出无法表示任意有限输入经算子放大后的结果，因此 v3 全幅声明继续 `ABSTAIN_RUNTIME_CONTRACT`；当前统一输入域改由 v7 共享指数输入与 mantissa/exponent 输出对表达。有限维 DAG 若只含有理数 `+,-,*,/` 运算且分母非零，可用任意精度整数分子/分母精确重放已编码算子。小格点实现包括 [exact_encoded_hopping_clenshaw_reference](d11_matrix_free_clenshaw_rounding.py) 和同文件 `exact_encoded_dense_sandwich_reference`；它们是密集 CPU oracle，不证明 producer 身份、canonical-operator/link enclosure、GPU dispatch、FTZ/DAZ 或生产范围。含非有理 primitive 时须由外向区间证明覆盖。D11 当前要求同一 snapshot 中的 RHS layout、v7 runtime receipt、实际 dispatch proof bytes 与独立 review 声明；CPU oracle 仅作算术对照，不替代运行时误差收据。

**D11 v7 全幅 reader 已实现；生产 dispatch 仍未认证。** 对 `float64/complex128` RHS 的所有实分量，令 $N_c$ 为总实分量数，$m=\max_j|x_j|$；若 $m>0$，以 `frexp(m)=(f,e)` 选共享指数 $e$，$f\in[1/2,1)$，逐分量执行 RN-even、gradual-underflow 的 $\hat x_s=\mathrm{scalbn}(x,-e)$；全零输入固定 $e=0$。必须证明 `max/frexp` 到 `scalbn` 阶段 FTZ/DAZ 关闭。精确缩放值处于 normal 区时该 binary64 分量精确；落入其下方时，即使舍入后为最小 normal，误差仍不超过 $2^{-1075}$。因此 $\|\hat x_s-x_s\|_2\le\delta_s=\lceil\sqrt{N_c}\rceil2^{-1075}$、$\|\hat x_s\|_2\le\sqrt{N_c}$。若 DAG 外包 $e_{DAG}\ge\|\hat y-\widetilde O\hat x_s\|_2$，且 $\|\widetilde O-O\|_2\le\eta$、$\|O\|_2\le M_O$，v7 在 mantissa 单位重放 $e_{DAG}+\eta\sqrt{N_c}+M_O\delta_s$；原 RHS 单位绝对误差为同一有理上界乘 $2^e$。reader 接受版本化 `(complex128 mantissa, int16 exponent)` 表示，固定输入指数范围 `[-1073,1024]`，并用整数 `ceil(sqrt(N_c))` 与 `Fraction` 计算；普通 complex128 decode 不在此合同内。v7 还要求 `input_domain.rhs_layout_sha256` 与同一 snapshot 的 layout v2 digest 完全相同，并冻结 `+0/-0` 输入缩放、L2 范数和输出字节语义；layout digest 绑定有序 axes、逐轴 byte strides、endianness 与 complex packing，等形状轴交换也会弃权。新增的 `scale_rhs_to_shared_binary_exponent` 是 CPU reference helper，不证明任何目标 CPU/GPU dispatch。v3-v6 旧全幅 receipt 不满足 v7 schema；v7 合成 receipt 的通过状态只代表有理 DAG 重放和 layout 字节一致，不等于 runtime、SU(3) source、算子桥或物理结果已通过。

**v7 全幅域的运行范围前提。** “all finite encoded RHS” 指固定 layout/shape/dtype 上所有有限 binary64 实分量，不意味着所有中间结果都可由普通 mantissa 表示。当前 reader 要求每个 DAG node 的 componentwise range enclosure 均不超过 binary64 最大有限值；生产合同只有在共享输入指数下所有实际中间值和输出都满足该范围时才成立。若有节点可能溢出，必须另实现 source-bound 分阶段重标/指数输出编码，并把编码、抵消、解码和误差写入同一 DAG；目前 v7 不做输出重标，故该情形一律 ABSTAIN_RUNTIME_CONTRACT。

**D11 canonical-operator bridge 的可复核充分界。** 为任意非交换有限维算子均可用乘积差分解。令 $S=G^2$、$\widetilde S=\widetilde G^2$、$O=SPS$、$\widetilde O=\widetilde S\widetilde P\widetilde S$，并以同一诱导范数给出 $g=\|G\|$、$\tilde g=\|\widetilde G\|$、$\delta_G\ge\|\widetilde G-G\|$、$p=\|P\|$、$\tilde p=\|\widetilde P\|$、$\delta_P\ge\|\widetilde P-P\|$。则

\[
\delta_S:=(\tilde g+g)\delta_G,\qquad
\|\widetilde S-S\|\le\delta_S,\qquad
\eta_O:=\delta_S\tilde p\|\widetilde S\|+
\|S\|\delta_P\|\widetilde S\|+
\|S\|p\delta_S,\qquad
\|\widetilde O-O\|\le\eta_O .
\]

该式分别替换左因子、中间多项式、右因子，不假设相互对易。对 degree-4 的 power-basis 表示 $P(H)=\sum_{k=0}^4 c_kH^k$、$\widetilde P(\widetilde H)=\sum_{k=0}^4\tilde c_k\widetilde H^k$，可用

\[
D_P:=\sum_{k=0}^4|\tilde c_k-c_k|\|\widetilde H\|^k+
\sum_{k=1}^4|c_k|\sum_{r=0}^{k-1}
\|\widetilde H\|^{k-1-r}\,\delta_H\,\|H\|^r,\qquad
\|\widetilde P-P\|\le D_P,\quad \delta_H\ge\|\widetilde H-H\|,
\]

并为所有范数、系数和舍入端点提供同 root 的外向界；在上式中取 $\delta_P=D_P$，或采用另有独立证明的更紧 $\delta_P$。不能从“$\delta_P$ 是任一上界”推出 $\delta_P\le D_P$。再将 $\eta_O$ 代入全幅缩放误差 $e_{DAG}+\eta_O\sqrt{N_c}+M_O\delta_s$。这只规定可接受的 deterministic bridge；实际 link/算子字节、SU(3) 条件、dispatch/DAG 和逐节点舍入 receipt 缺失时，不能计算 production $\eta_O$，仍弃权。

**可选的原风险数值外包（不替代 bounded block-risk）。** 若同时保留 D04/D06 的原 risk-ratio estimand，对一组 $n$ 个评分 $z_i$，其中 $s_z^2$ 是 ddof=1 样本方差，当前风险 $R=s_z^2+(\bar z-1)^2$ 可重写为

\[
R=\frac1n\sum_i(z_i-1)^2+\frac{s_z^2}{n},\qquad
s_z^2=\frac{\sum_{i<j}(z_i-z_j)^2}{n(n-1)}.
\]

给同一 draw 的每个 $z_i$ 外向盒后，可分别外包单点平方与所有 pairwise difference-square，得到 $R$ 盒；分母风险下端非正即弃权。每个 paired draw 的 ratio 逐盒传播后，对上下端序列应用同一冻结线性 quantile，可得纯数值 hull。它不补抽样覆盖、链依赖、complete denominator 或 source lineage，不改变 bounded block-risk 这个独立 estimand；有未决/失败 draw 时须按该 estimand 原有完整分母规则处理。

**测试精简。** 沿用现有 D11 测试文件；等长轴交换负控并入已有 source-snapshot reader 测试，没有新建测试文件。保留 audit 分母/source binding、all-finite layout digest 拒收、输入缩放、指数端点、欠报 scale error 和旧全幅 schema fail-closed；移除只断言 Optimize README 固定英文措辞的两行，改为检查 README 确实列入 artifact manifest。

**Astra 复核后的数值限定。** “缩放结果仍为 normal 时精确”须按精确实数 $2^{-e}x_j$ 是否处在 normal 区判断，不能只看舍入结果的 dtype；若它略低于最小 normal，RN-even 可能舍入到最小 normal，误差仍不超过 $2^{-1075}$（例如 $e=1$、$x_j=\texttt{0x1.fffffffffffffp-1022}$）。$N_c$ 对 $d$ 个 complex 分量取 $2d$，max 分别检查实部和虚部。令 $e_{DAG}\ge\|\hat y-\widetilde O\hat x_s\|_2$，则固定线性算子下的 RHS 原单位**绝对误差**为 $2^e(e_{DAG}+\eta\sqrt{N_c}+M_O\delta_s)$。$2^{-1075}$、$2^{1024}$ 及最终误差界不得先转成 binary64；用精确 dyadic/rational 或带向外舍入的 mantissa/exponent 保存，并用整数算法求 $\lceil\sqrt{N_c}\rceil$。共享指数 $e$ 是输入缩放指数，输出 mantissa 可以大于 1；不另做输出归一化，除非另行证明新指数范围与重标误差。

**下一步只收真实 producer/reviewer 包。** D04/D06 到包后，先输出 `source → preflight → paired planned IDs → C/A/f0 enclosures → per-arm failure denominator → risk-ratio + bounded-risk → coverage/α → decision` 文本表；没有开放快照时不再扩展重复 synthetic optimizer。D11 当前 gate 采用 v7 全幅合同；producer 须提交实际 field header/layout、dispatch、逐节点 error/range proof、缩放/FTZ/DAZ、SU(3) source、operator bridge、消费者 ABI 和 independent review，reader 按同一 snapshot 重放。若真实运行接口不能输出共享指数 pair，则维持 `ABSTAIN_RUNTIME_CONTRACT`。局部 CPU 测试不解除 D04/D06/D11 的生产认证门。

| 待交付 | 审核入口与结果表 | 验收或弃权 |
|---|---|---|
| D04 独立 candidate-blind E-reference | [evaluate_d04_raw_snapshot](d04_raw_reference.py)；表列有序 E IDs、PP-even/A4P-odd 的单位和符号、冻结窗口/态数/协方差、全部拟合状态、GOF 与参考集合 | 逐项通过冻结的 fit/shift/GOF 门。对物理目标另证明联合参考集合覆盖，计入遗漏态和实际链律。只验证固定参考时注明条件 estimand。 |
| D06 生产计划与结果 | owner 在运行前 pin E、split、训练参数、三臂唯一 start、时间与配对计划 IDs 的 preflight root；结果 manifest 回链此 root，并由独立可信渠道 pin 结果摘要。提交原始 solver 事件、完整成本和比对表；[预算检查](d06_budget_receipt.py)。 | 以 (preflight root,split,block,arm) 左连结果，每臂整次 RunSpec 最多 160 次 objective/gradient，包括 probes 和 retries。每个键恰好一个终态；错臂、重复、未计划或失行、无法认证的失败均使 D06 弃权。 |
| D06 同源数值外包 | 每个完整键在 t=2,3,4,5 给 C、A、共同 f0 的字节位置、轴/端序、单位、端点 bits 或有理数、求解残差到误差的界、拟合允许域、归约顺序及算法版本。重放并列出 nominal、外向上下端、最大盒宽与对应键。[数值传播](d06_numeric_error_bound.py) | A 和 f0 的下端严格正；有符号 C 区间除以正分母，得到含 nominal 的 q 盒。由距 1 最近/最远处取 clipped square 的上下界，四时刻等权平均。认证的 solver failure 允许无 operands，唯一 score 为精确 [1,1]，保留在 planned 分母。每臂 planned=complete+authenticated failure+unresolved，要求 unresolved=0。包含 nominal 本身不能证实源盒有效。 |
| D06 两种总体风险检验 | [有界风险 reducer](bounded_block_risk.py)、[快照读取](source_reader.py)。分别列 paired IDs、每臂失败率、成本分项、每项 LCB、依赖与 α 账本；共享 f0 的所有允许成员各自贯穿全部臂和块，然后取最坏值。 | 风险比原路线要求对 same-budget SLSQP、degree-4 Chebyshev 的两项风险比各自在 $L=2,5,10$ 三种块长上的 hull 下端均 >10/9 且有有效覆盖。并列 bounded-risk 的三个下界须全 >0，见下文。若两 estimand 均能触发声明，须事前登记 gatekeeping 或联合错误率分配。 |
| D11 统一运行时算术 | learned-smear 与 degree-4 各自绑定实际编译产物/dispatch、DAG、逐节点舍入传播、动态范围及总误差。 | v2 保留为受限域历史 schema；v3 全幅普通 binary64 输出 fail closed；当前合同要求 v7 全幅有限 RHS，并把有序 axes、byte strides、endianness、complex packing 的 layout digest 纳入 runtime claim。仍需真实 field header、dispatch proof、SU(3) bridge 和独立 review。 |

**D04 至 D06 的同源外包。** 运行前固定训练结果和 E-reference，按 `(preflight_root,split,block_id,arm)` 左连接。三臂的同一块须逐项匹配有序 trajectory、source 与时间切片。生产导出分开记录“算法报告的点值”和“包括求解、拟合、舍入误差的外包”。按以下顺序重算。

1. 对线性求解 $M\hat x=b-r$，选择可验证的近似左逆 $P$。在同一个诱导范数下外向验证 $\|I-PM\|\le\eta<1$，则 $\|x-\hat x\|\le\|P(b-M\hat x)\|/(1-\eta)$。残差在原系统上重新外包，包含输入量化和算术误差。可复用等价的已证逆范数界；求解器日志中的相对残差本身不确定解误差。
2. 每个完成行将两条传播子和算子误差沿冻结的 contraction 归约到 $C(t)$。例如对 $x^\dagger K y$ 和固定精确 $K$，上界加上 $\|K\|(e_x\|\hat y\|+\|\hat x\|e_y+e_xe_y)$ 以及实际收缩舍入项。若 $K$ 仅有外包，还要传播其扰动。当前首要 bounded-risk estimand 条件于 candidate-blind 冻结 E-reference；若沿用固定振幅，必须逐键绑定该振幅与共同 $f_0$ 的数值外包。不能把 `f0_scale_bounds` 当成振幅重拟合的证明。若另行推广到共同 D04 质量子域 $D$ 并随 $m$ 重拟合 $A(m)$，须捕获 $t=6,7,8$ 原始输入、冻结权重/协方差、mask 与拟合规则，对同一个 $m$ 外向重算全部臂/block/time 的 $A(m)$，并核对正分母；现有 D06 `f0` scale reader 不覆盖这条重拟合路线。记录原数组字节范围、dtype/端序、单位、所用精度和舍入、拟合支路、端点以及各界的来源。随后按表中的除法与截断平方传播。
3. 设同一子域 $D$ 下三臂的最终 score 盒为 $[l_{iaD},u_{iaD}]$。经认证失败的臂保留 $[1,1]$；另外两臂各按其自己的终态编码。每臂列 planned/complete/authenticated_failure/unresolved，任何 unresolved 令关联的比较弃权。候选风险的样本下端为 $\min_D n^{-1}\sum_i l_{iWD}$，对照 $a$ 的差值下端为 $\min_D n^{-1}\sum_i(l_{iaD}-(10/9)u_{iWD})$。子域须覆盖全部允许质量；独立抽取各臂最有利参考会破坏配对。[参考域与风险外包](d06_reference_f0_union.py)

**D06 已选声明顺序与覆盖账本。** 先按原协议检验两项 risk ratio（各 $.025$），仅在原检验有实际覆盖依据且整个 family 通过后，才允许 bounded-risk 作为第二项确认性联合声明；两项始终分别报告。此固定顺序可在每个 family 的整项错误率各自受控时控制至少一次错误声明的概率；若原 risk-ratio family 未通过，bounded-risk 只作非确认性的条件诊断，不单独宣称通过。若要把 bounded-risk 作为独立确认性声明，必须在看数据前重新分配总错误率并相应改写各门槛。

bounded-risk 默认采用实际三臂配对结果的来源绑定 dependency graph，图未获证明时不从样本相关性估计颜色数。对 $X_W$、$X_S-(10/9)X_W$、$X_C-(10/9)X_W$ 三列使用支持宽度 $1,19/9,19/9$，预留 $.010$ 给 D04 联合参考域，$.001$ 给同一 score 路径向所用定理抽样律的 TV 转移，其余 $.039$ 等分为三项单侧尾 $.013$。若有多个独立转移事件，其总成本必须落在同一预算内。训练和调参产物必须事前冻结，并证明相应条件抽样律满足所用界，或直接证明包含共同随机量的联合律。直接对实际抽样律成立的图界无需支付路径转移。以平稳中心估计实际有限计划均值时，另扣 $n^{-1}\sum_i w_{ij}\delta_i$ 的逐块边际 TV 偏移。用上述样本下端扣除半径和适用的偏移，三列均严格为正才通过该路线。登记值未绑定实际生成律前只能给条件结果；固定尾概率的现有 reader 必须与本项分配相容。每份诊断还固定列 method_id | claim_scope | alpha_ledger | denominator_rule：默认 dependency-graph bounded-risk 路线给 \(W,S-(10/9)W,C-(10/9)W\) 三个同时下界，各用 0.013；shared-\(f_0\) Markov-IUT 路线则以 0.039 检验各 fixed-null component，利用任一真零假设控制联合错误，不除以 2，但它输出 joint PASS/ABSTAIN，正分母 witness 不是正风险的数值下界。两种方法不互换尾概率、不混并结果；两种 estimand 都可能触发对外声明时须按现有 gatekeeping 条款预注册整体错误率。

若使用有限 dependency graph 而非独立完整运行，必须对每个计划 block 的三维配对结果一起绑定图、生成律和着色；各颜色类所需的联合独立不能从 ID 间距或样本相关估计推出。可审计的单侧图界为
\[
\epsilon_{j,graph}=\sqrt{\frac{\kappa\log(1/a_j)}{2n^2}\sum_{i=1}^n w_{ij}^2},\qquad
\epsilon_{j,graph}=w_j\sqrt{\frac{\kappa\log(1/a_j)}{2n}}\ \text{(等宽)} ,
\]
其中 $\kappa$ 是来源证明的 fractional-chromatic-number 上界，$w_{ij}$ 是第 $i$ 个 planned paired block 对第 $j$ 个风险列的支持宽度；固定失效行仍按合同编码并留在 $n$ 中。图的结构/hash 检查只验证所交对象，不验证物理生成律。若三个比较共用一项联合声明，须将其族错误率显式分配到 $a_j$，并继续满足上式前的总 α 账本。[Janson (2004), Theorem 2.1](https://www2.math.uu.se/~svantejs/papers/sj150.pdf#page=3)

**D11 默认审核域。** 当前 [runtime receipt](d11_runtime_arithmetic_contract.py) 对生产统一声明固定为 source-bound RHS layout 上的 `all_finite_encoded_rhs`。令 $N_c$ 为该 layout 中的实分量数；由共享指数 $e$ 将任意有限 RHS 缩放为 $\hat x_s$。输入缩放误差上界为 $\delta_s=\lceil\sqrt{N_c}\rceil2^{-1075}$，且 $\|\hat x_s\|_2\le\sqrt{N_c}$。设 $e_{DAG}$ 为实际运行相对已编码精确算子的 mantissa 空间统一误差，$\eta\ge\|\widetilde O-O\|_2$，$M_O\ge\|O\|_2$，则
\[
E_s=e_{DAG}+\eta\lceil\sqrt{N_c}\rceil+M_O\delta_s,
\qquad E_{physical}=2^e E_s.
\]
必须把输入缩放、每个节点舍入/范围、FMA/reassociation、全部 reduction 和 division 路径、渐进下溢/FTZ/DAZ、输出 pair 写入及消费者布局都纳入 pinned DAG；未知 dispatch、中间溢出或未证的解码会弃权。reader 只重放 exact rational 声明，并检查 captured layout v2 digest 与 v7 receipt 的 `rhs_layout_sha256` 相等；layout digest 覆盖有序 axes、byte strides、endianness 与 complex packing。它不认证 binary 实际遵循 DAG、proof 内容正确或 reviewer 身份。v7 的文本诊断逐 dispatch 列 `layout/hash | ordered axes/strides | dtype/endianness/packing | node range/local error/parent gain | E_s | 2^e E_s semantics | proof/review status`。

**诊断图或等价文本流程。** 每次交付用一张 source→preflight→完整计划左连接→operand enclosure→paired score/风险→dependence 与 α→decision 流程图，或等价的分步文本表；按 arm/block/time 列 planned、complete、authenticated failure、unresolved、abstained。D04 附各窗口/态数与拟合失败表；D11 附实际算子 DAG 的逐节点误差传播表。图注/文本注明 synthetic、archive 或 production 来源、source hash 和未验证门。

**配对及共享参考的手算诊断。** 一个完整 block 内令三臂在四个时刻均有 $C/A=1$，共同参考成员取常数 $f_0=1$ 或 2。由 $X=\min((1/f_0-1)^2,1)$，每个成员的三臂损失分别全为 0 或全为 $1/4$；两个基线各自的对比 $X_{base}-(10/9)X_W$ 都只能为 0 或 $-1/36$。若声称得到正对比 $1/4$，可直接定位到交叉使用参考成员的错误。仅有逐臂边际盒时仍可保守外包，但外包另一端不可当作可达的配对改善。这个例子只检查 reducer 的配对语义。

## 历史记录（仅供审计）

<details>
<summary>展开开发诊断、条件推导及历次已过期的工作指引</summary>

## 开工单：三臂配对、外包盒与 D11 运行算术

1. 从冻结的 RunSpec 导出主键 `(snapshot, split, block_id, arm, time)` 的**完整计划表**。三个臂使用同一 block 顺序、相同 fit/eval 切分及同一个 candidate-blind E/reference 摘要。将实际结果左连接到计划表，列出重复、意外或缺失的键，按臂列出 callback 账、求解失败和缺证据数。明确 solver failure 按既有合同记 loss=1；缺运行记录不能改填为失败，整项确认性判定弃权。
2. 对冻结定义 `q_theta(t)=C_theta(t)/(A_theta*f0(t))`，先以 source-bound RunSpec/solver-event ledger 按 (snapshot, split, block_id, arm) 分流，再处理数值量。COMPLETE 臂必须给四个冻结时间点的同源 C/A 与共同 candidate-blind f0 外向盒、单位、生成输入/算法摘要，并要求 A_L>0、f0_L>0；AUTHENTICATED_SOLVER_FAILURE 臂须有与计划键相符的失败事件和预注册失败范围，可没有 C/A/f0/q，最终只生成 failure_override=true、exact_score_lower_fraction=exact_score_upper_fraction=1/1 的 planned score row。MISSING、冲突、重复键、错臂、无匹配失败日志的缺量一律整项 ABSTAIN。producer 不得把 dummy operands/NaN 写入 source snapshot 或声称它们是物理 q；当前 dense numeric helper 仅在显式失败掩码下于内存副本使用 scratch placeholders 适配数组接口，并在返回值中屏蔽这些 q 区间。只有 score `[1,1]` 具有失败合同含义。对 COMPLETE 行逐项区分确定性算术外界与随机覆盖集，完整传播到 clipped score interval；全部 planned block/arm 行左连接后再交现有 score_interval_rows reducer。
3. 对总体风险，另附 block 生成方案、初始分布和 burn-in、跨 block/跨臂的耦合、浓缩或校准方法与适用证据。三臂共用同一 block 的配对随机性应保留。相邻链段的 block ID 不构成独立性证据。现行风险比协议分别报告 SLSQP 和 degree-4 强基线的 hull 与阈值 10/9。并列的 bounded-risk Hoeffding 路线须核对文末三项下界的固定 α；随机外包或初始路径 TV 若额外消耗 α，现有 reader 只能给条件诊断。
4. **D11 有界域统一误差与全幅拒绝分开记账。** 在实际执行端记录二进制与 dispatch（CPU/GPU、具体 BLAS/kernel、编译选项和指令路径）、布局/dtype、round-to-nearest、FTZ/DAZ、复数点积 reduction/FMA、除法、系数 bits 和中间量范围。将路径逐项对应已审的局部误差常数，覆盖声明域内所有 RHS；不同 dispatch 各自出具证明或限定适用域。已有 learned-smear 的 36 次 Y 账本对应其特定 DAG，degree-4 强基线须绑定自己的 DAG。报告标注目标为已存系数还是包括生成系数的误差。缺 runtime receipt 时只交有限 panel 外包，未覆盖域记 `ABSTAIN_RUNTIME_CONTRACT`。普通 complex128 的全幅 v3 已有溢出反例，继续拒绝；重新开放须给版本化超范围输出编码及完整 encode/decode 算术证明。

**已知局部算术反例：**当前 `local_learned_smear_total_roundoff_envelope.py` 对复数数组除以 12 采用条件性的每实分量 `2u` allowance。binary64 输入 `0x1.c230e4c91c231p-4` 经 NumPy `complex128 / 12.` 得 `0x1.2c20988612c20p-7`，而对精确有理数 `x/12` 最近舍入为 `0x1.2c20988612c21p-7`；本地复算误差为 `1.137295... u |x/12|`。这否定该路径上的单次 `u` 除法假设，但不证明完整 Y 界失效；目前 `2u` 仍只是该观察支持的条件模型，不是 NumPy dispatch / BLAS / GPU 的运行保证。producer 要么为目标路径证明相同或更强的逐实分量界，要么把误差常数/适用域扩大并重新传播，不能引用一次负控代替 runtime receipt。可审计的候选 primitive 是对实、虚分量分别乘以位模式固定的 binary64 常数 r=0x1.5555555555555p-4；推导和适用条件见文末“D11 /12 primitive 精化”。

最终文本表按臂并列 `N_planned / solver_failed / missing_receipt / paired`、score 盒宽和成本，并逐项注明估计的是固定 E-reference 条件风险还是已覆盖的物理参考风险。

文字流：`冻结 RunSpec -> 完整三臂计划键 -> 绑定同源 C/A 与共同 E-reference f0 盒 -> q/score 外向传播 -> 保留 solver failure=1、缺 receipt=ABSTAIN -> 配对两项 LCB + 依赖/覆盖审查`。

### 当前控制状态（2026-12-03；以下替代早期“等待选择”交接）

研究合同已给出可审阅的方法默认值：D04 用独立、candidate-blind E-chain PP/A4P 联合拟合；D06 保留 trainable-$W$ 对同预算 SLSQP 和 degree-4 Chebyshev 两项对比、`F=2`、`r_star=10/9`；bounded block-risk 是用户已接受的并列 estimand；D11 degree-4 Bernstein/Chebyshev 强谱算符和 160-call 单任务预算也已写入合同。D06 bounded-risk Markov 路线现除两态 reversible stress 外，又有非可逆 19 态已知-gap/初始-TV 图文校准，但仍只是合成覆盖证据。D04 iid 与 AR(1) nested-bootstrap reader 已改成将失败 refit 作为最不利上尾超越计入保守 p 值；既有 v1 报告的所有内层拟合均成功，因此历史数值不变。D11 已有 O(d) Clenshaw 机制诊断、uniform residual 到 Gaussian sandwich 的有理误差预算，并新增正且端点保持的有理根候选 `Q(U)=2U(I+U)^{-1}`；其标量理论上界为 `4/27`，但 solver 的 uniform residual 和总成本尚未测量。局域 learned-smear toy 的收敛比较仍只代表同族教师的 operator-mimic 表达能力，不是物理优势。Wilson F-lane 有限-$N_t$ q/h/x sector 对应也已作为独立审阅前的方法提案登记，见 [`tasks/wilson_loop/todo.md`](../wilson_loop/todo.md)。TODO 仍开着，因为 E-reference 与配对 solver receipts、独立统计/算符审阅、生产成本测量和相应授权缺失。维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`；不读封存 split、不启动 GPU/QUDA。下方早期时间戳条目保留审计历史，方法选择以本节和文末最新 handoff 为准。

2026-11-28 跨任务复核补充：Pion 除 `m_eff(4)` 正两态谱不可识别性反例外，又构造出两组 ground mass 相差 `0.30`、振幅全正且在四个预选时间比值内约 `1.8e-15` 重合的周期谱；这仍只是方法反例，不是 Optimize 数据，也不替代其 D04 reference。Pion 另有仅在 per-unit positivity/质量上界成立时的充分污染阈值；Wilson F lane 的 24 个遗漏静态态重复面板显示固定 2×2 GLS delta 上界在该失配 toy 下 familywise 为 `0/24`。这些结论都不是 Optimize 的 reference 或 solver 数据，不能替代 D04 E-reference、D06 paired macroblocks 或 D11 SU(3) receipt。本轮不重跑已有 Optimize synthetic 网格；在新授权输入之前，不再用 seed-only 扩样来制造“推进”。

### 2026-12-02 D06 objective/gradient call cap 的独立预算收据

代码复核发现一个合同/reader 接缝：`research_contract_v1.json` 写有每个比较臂最多 `160` 次 objective/gradient evaluations、每臂一个预先冻结的 start；`paired_cost_accounting.py` 能汇总 objective/gradient calls 与全批次时间，但 `COST_LEDGER_COMPLETE` 只代表成本行完整且环境可比，当前不判断调用是否超出 160。`source_reader.py` 目前只要求三个 D06 路线共用 `budget_receipt` hash，尚未解析并重算该收据内容。故不得把成本账本完整误读成调用预算合格。

**冻结的理论/接口约束：**预算单位为一个配对 D06 `RunSpec` 的整臂调用总数，三臂分别计算，不按 macroblock 重置 cap。每臂一个冻结 initialization/start；所有 objective 调用、analytic-gradient 评估、有限差分 probe、模型/窗口选择期间调用、失败后的 recovery/retry 中实际发生的 objective/gradient 调用都计入同一 `160` cap。固定候选生成后对 paired macroblocks 的 score inference 单独记入 cost ledger；若该流程实际再次调用 objective/gradient，仍须计数。任何额外 start、缺失调用记录、事件顺序缺口，或日志重算与 solver 原生 `nfev/njev` 不一致均 `ABSTAIN`。这一定义不改变 `trainable-W` 对 same-budget SLSQP 及 fixed degree-4 Chebyshev 的两项比较，也不把 inference 秒数误称为优化调用数。

下一步实现 source-snapshot 版 `budget_receipt` reader：receipt 绑定 RunSpec SHA、arm ID、cap=160、唯一 start ID、单调事件序号和每事件的阶段/调用类别/objective_calls/gradient_calls；reader 从已捕获 bytes 重算每臂总数，并与 solver 汇总收据对账。`COST_LEDGER_COMPLETE` 与 `CALL_BUDGET_PASS` 保持两个状态字段，三臂的 budget denominator 单独报告 planned/valid/failed/abstained。定向负控必须证明：160 接受、161 拒绝；一条被漏记的 finite-difference objective probe、重复/跳号 event、第二个 start、recovery 未计数和 `nfev/njev` 不一致都拒绝；失败 run 的已发生调用仍计入 assigned-arm denominator。文字诊断输出按臂并列 cap、objective/gradient 分项、有限差分/recovery 调用数、总调用与完整成本；此实现只验证预算合同，不证明 solver 收敛、总成本公平或物理 score。

### 2026-11-30 D06 两种 estimand 的事件计数与 D04/D11 理论边界

本补充把两个并列风险 estimand 的多重性分开冻结，防止把研究合同中的 family_size=2 套到另一条推断器。

**D06 原始风险比路线。**rho_SLSQP=R_SLSQP/R_W 与 rho_Cheb=R_Cheb/R_W 是两个单侧比较，因此 F=2、各自 alpha=0.025；既定 block-length hull 与 r_star=10/9 保持不变。已知 synthetic AR(1) screen 显示 percentile hull 欠覆盖，故这条路线仍 UNCERTIFIED，不得以 bootstrap draw 数多或 reducer 通过改判校准成功。

**D06 bounded block-risk 路线。**这是独立 estimand，不改写原风险比。每个 planned macroblock/arm 用四个时间点 t=2,3,4,5 的 X_bθ=mean_t min((q_bθ(t)-1)^2,1)；明确 solver failure 的 assigned arm 记最大损失 1 并留在分母。F=2 仍表示两个 comparator（同预算 SLSQP、degree-4 Chebyshev），但 Markov 决策需同时控制 B=F+1=3 个事件：共享 W 风险均值的下界大于 0，以及两项 E[X_c-(10/9)X_W] 的下界大于 0。IID 条件路线每事件使用 0.05/3；Markov 路线对同一完整路径的联合事件先付一次 TV，再按 (0.05-TV)/3 分配三个 concentration tails。当前 helper 已实现这三个事件与一次 TV 项；风险比 JSON 中的 F=2/.025 不适用于该 helper。

二者若将来都能触发确认性声明，必须在打开确认数据前预定主次 gatekeeping，或把 0.05 再在两 estimand 间共同分配；不能分别按 alpha=0.05 计算后挑可发布的一条。流程图应分别画：两项 ratio lower bounds + 风险比欠覆盖门；以及 shared positive-W denominator + 两个 bounded contrasts + TV/3 alpha 分账。图表保留三臂完整 paired-block 分母、失败/弃权、setup/training/solve/inference/I/O/recovery 全成本和 planned/valid/failed/abstained。

**D04 reference 的可证范围。**candidate-blind E-chain、PP-even/A4P-odd 联合拟合、冻结窗口/协方差与质量门保持合同默认。25% covariance shrinkage、正则化 Hessian 或近似 chi-square p-value 本身不证明有限样本覆盖。若 null 下的均值协方差确知且高斯模型成立，可对正确 rank/dof 的 whitened quadratic form 用精确 chi-square 校准；否则须用经独立依赖结构审查的 calibration/依赖感知 bootstrap 或有效同时均值置信集合反演。新图应画六个窗口/态数拟合、paired shift、GOF 拒绝率校准曲线、拟合失败和完整 outer/inner 分母。没有 E-chain 原始 bytes 与有效校准时 D04 不出 reference pass，也不能据此运行确认性风险比。

**D11 degree-4 strong baseline 的可审计理论合同。**对周期空间平移 T_i 为酉算符，
$$
-H=\sum_{i=1}^3 (2I-T_i-T_i^\dagger),\qquad
\langle\psi,-H\psi\rangle=\sum_i\|(T_i-I)\psi\|^2\le12\|\psi\|^2,
$$
所以 H 的数学谱域为 [-12,0]，y=I+H/12∈[0,1]。Bernstein 形式 P4(y)=sum_i b_i C(4,i)y^i(1-y)^(4-i)，配合 0<=b0<=...<=b4=1，给出 0<=P4<=1、P4'(y)>=0 和 P4(1)=1。G=I+0.10 sum_i(T_i+T_i^dagger)=1.6I+0.1H，故其谱在 [0.4,1.6]，共同 sandwich G²P4(H)G² 半正定且范数不超过 1.6^4=6.5536；只有实际存在 H=0 mode 时才达到端点值。该谱证明只需 U(3) unitarity，物理生产仍须独立 SU(3) provenance/determinant receipt。160-call cap 应在实际 RunSpec 中逐项计 objective、gradient、finite-difference、restart 与 failure-recovery 工作；CPU optimizer 的调用计数不能代替 walltime。诊断图给出谱响应、dense/matrix-free 对照、unitarity/determinant residual、跨臂公平成本和 failed-run denominator。没有受审 source/operator receipt 与真实成本账本仍维持 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。

下一步不是新增合成 seed 扫描，而是按各段的源字节/校准 receipt 门逐项收齐；方法分账图和上述文字流可先交付为诊断，不能替代真实 reference、paired solver package 或独立审阅。

### 2026-11-28 D06 有界风险输入的实数与范围 fail-closed 补齐

检查 D06 两个 risk-decision 入口时发现，它们把调用者提供的矩阵直接 `np.asarray(..., dtype=float64)`。NumPy 会对复数发出 warning 后静默丢弃虚部；超出 float64 的 Python 大整数会向外抛 `OverflowError`；字符串和布尔也会被隐式转成看似有效的风险值。现让 iid empirical-Bernstein 与 Markov pseudo-gap 两路共用严格实数数值数组转换：只接受整数/浮点数组，显式拒绝 complex、object/string、bool 与不可表示形状/转换；之后再由原有 `[0,1]` 有界性检查挡住非有限、负数或超界值。q→bounded-loss 映射本身未改，solver failure 仍必须显式标记并计最大损失 1。

文字诊断：`raw block score matrix -> require rectangular int/float dtype -> reject complex/object/string/bool without projection -> float64 conversion -> finite [0,1] and failure-mask checks -> iid or Markov decision`。负控覆盖复数带非零虚部、`10**400`、数值字符串和布尔矩阵；窄范围回归 **37 passed**，本轮 PR #6 全套 CPU tests **496 passed**。这关闭的是输入类型/数值转换旁路，不验证 macroblock 来源、独立性或 `gamma_ps`/TV receipt，也不校准 bounded block-risk coverage；D04 风险比 estimand 保持独立，D06 两项对比仍是 trainable-W vs 同预算 SLSQP 和 degree-4 Chebyshev，`r_star=10/9` 不变。没有访问 measurement/calibration/sealed bytes、没有新跑 synthetic panels、没有 GPU/QUDA；物理状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 D04 raw E-chain reader 与联合拟合诊断

新增 [`d04_raw_reference.py`](d04_raw_reference.py)：从同一 `SourceByteSnapshot` 读取严格 schema 的 manifest、source-protocol JSON 与 raw correlator NPZ；核对 protocol bytes 是否匹配 manifest 摘要，并核对 `S16T16`/quenched Wilson/`kappa=0.14`、PP channel/dimension order、升序 config/trajectory IDs、全部 source hashes 和 closed split；明确拒绝 complex data 而不隐式取实部。按合同作 PP-even 与 A4P-odd fold，共用 `t=2..8` covariance、25% 对角 shrinkage 和 `1e-10` relative eigenvalue floor，跑六种 `tmin={2,3,4}` × `nstates={2,3}` joint fit，每种三 deterministic starts，并记录不收敛、边界和近简并谱诊断。图文/结果范围见[报告](d04_raw_reference_cpu_20261126_v1/README.md)。

synthetic fixture 的六拟合分母为 `6/6/0/0`，18 个 multistart 中 17 个收敛、1 个失败；`tmin=3` 两态拟合恢复输入 `a_t m_0=0.32` 为 `0.3200056`。三态拟合出现小能隙，报告保留该弱可识别警告。测试也覆盖捕获后改写源文件、folding、封存 split、坏 ID、complex 数据、stale bytes 与 protocol hash 不匹配；本次新增定向测试 **7 passed**。所有这些都是合成 CPU 软件证据。

这个入口仍**不输出 gate-ready summary**。之后新增的 D04 synthetic MBB 报告已给出依赖敏感度下的 bootstrap mass interval 和 PP/A4P/window/model paired-SE 位移；但它没有 E-chain dependence/provenance receipt、独立 reviewer/授权，也未校准拟合 GOF 的有限样本行为，故只关闭 CPU 方法实现，不关闭 reference gate。下一步仍需独立复核 PP/A4P 符号、channel source/sink 约定、block bootstrap 与 mass-shift 统计定义；随后从同一次获准读取派生 raw receipt 与 D04 envelope，再接同 snapshot gate。没有经审阅的获准 E-chain bytes 前不生成 reference pass，不读 sealed data、不启动 GPU/QUDA，`NOT_READY/UNCERTIFIED`、`physical_score=null` 不变。

## 下一次执行包（默认研究输入已自选）

不要再重复同一合成 generator 的 panel、block length 或 seed 扫描。下一步只接入**明确获准的 development/calibration bytes**；没有完整 bytes 与来源/审阅收据时，继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

1. **D04 reference package：**独立于 Optimize score/evaluation chain 的 candidate-blind E-chain；包含零动量 PP-even 与 local A4P-odd correlators、升序 configuration/trajectory IDs、`S16T16`/Wilson/`kappa=0.14`/时间边界与协议 hash、源文件 SHA-256。按 `research_contract_v1.json` 固定 joint two-state PP(n=0,8,16)+A4P 拟合：主窗 `t=3..8`，`tmin={2,3,4}`、`nstates={2,3}`，25% 对角 shrinkage 与 `1e-10` 特征值 floor；不得按 arm 改窗或协方差。D04 必须同时满足相对 mass error `<=5%`、`p>=0.01`、PP/A4P 与窗口/模型差异 `<=2.5` paired SE、无边界命中；任一失败就不计算确认性风险比。
2. **D06 三臂 paired package：**相同 macroblock IDs/配置/随机数计划上的 trainable-W、同预算 SLSQP、degree-4 Chebyshev；锁定 order 与时间点 `(2,3,4,5)`，每个 block 保存三臂四时 q 值、failure mask、solver status、objective/gradient calls、residual/KKT 和分项时间。主判定保留 `rho_SLSQP=R_SLSQP/R_W` 与 `rho_Cheb=R_Cheb/R_W` 两项，`r_star=10/9`、总单侧 alpha `0.05` 对两项 Bonferroni 分配、10,000 paired draws、block length `{2,5,10}` 的 lower-bound hull 必须对两项都超过 `10/9`；零/非法风险直接 `ABSTAIN_RATIO_UNDEFINED`，失败臂按冻结 penalty 留在分母。Markov 路线另外需要同一 paired macroblock chain 的独立 `gamma_ps`、burn-in、post-burn-in TV 和固定 score-support receipts；它不能由轨迹间距或 ESS 代替。
3. **D11 operator package：**同一 source snapshot 绑定 spatial link bytes、维度/边界、operator code、SU(3) provenance/determinant-unitarity receipt 与 `H`/source metadata；按合同的 degree-4 Bernstein controls、`H∈[-12,0]`、`y=I+H/12`、`P4(y)=sum b_i C(4,i)y^i(1-y)^(4-i)`、`0<=b0<=...<=b4=1` 和 `G^2 P4(H) G^2` 计算。160 objective/gradient-call cap 内同 budget，不 clipping、不以数学 U(3) 谱界冒充物理 SU(3) provenance。

**图文验收物：**同一配对 panel 的两项 log-risk-ratio 区间图（标出 `10/9` 门和完整分母）；每臂 calls/time/residual/KKT/训练与 setup 成本分解图；D04 所有窗口/态数诊断；D11 positivity、spectral response 与来源 hash 流程图。报告必须保留 `planned/valid/failed/abstained`，并说明数据 split、CPU/GPU、精度、线程数和是否计入训练成本。Independent review 与相应数据/设备授权仍是进入真实评估前的条件；不能用新 schema 或合成图声称物理 gate 通过。

### 2026-11-27 当前 CPU 验证快照

当前 PR #6 checkout 的 Optimize 专项文件集 `tests/test_optimize*.py` 为 **159 passed**；Wilson 专项文件集 `tests/test_wilson*.py` 为 **195 passed**（含 11 个 transfer-trace reader/report hash checks）。Optimize+Wilson 定向集合为 **354 passed**，PR #6 当前完整 CPU suite **437 passed**。PR #5 Pion 当前完整 CPU suite **268 passed**（包含同快照 common-bias receipt consistency checks）；Pion TODO 与其工作树分开更新。所有结果只代表 CPU 软件/公式回归；没有产生真实 E-reference、生产 paired solver/cost、SU(3) operator evidence、独立 review 或数据授权，不能升级 `NOT_READY/UNCERTIFIED` 或设置 `physical_score`。

### 2026-11-26 历史附件链接审计

本文件 115 个 Markdown links 均已可解析：当前 checkout 内的目标保持相对路径；原历史报告/决策文件已从当前 checkout 移除的 61 个链接，现固定指向 fork 中仍可达的 Git commit permalink。历史正文、数字与结论未改写；这些旧报告仍只作为其原有范围内的历史诊断，不是新的物理证据。

### 2026-11-26 trainable-W / SLSQP / degree-4 Chebyshev 扩样比较

为避免旧版每 cell 仅 3 个合成 panel 就判断 learned-W 稳定性，将 [`trainable_w_stress_diagnostic.py`](trainable_w_stress_diagnostic.py) 扩成可预设独立 panel 数，并增加 cell-median 配对 bootstrap bands 和 Chebyshev-4 的直接 heldout contrast。紧凑可审阅包（含 240 行逐 panel 配对表、协议、三张图和 SHA-256）在[报告目录](trainable_w_replication_20261126_v1/README.md)；完整 trace 与合成输入数组由 `protocol.json` 指定的 seed/source 可重建到本机 `results/` 输出目录。

扩样固定每格 20 个独立 synthetic panel，共 12 格、240 panels；每 panel 两个 fit link + 两个独立 heldout link，并行配对 trainable-W SLSQP、trainable-W L-BFGS-B、固定-W width-2 SLSQP、与 joint width-2 参数数目相同的 fixed-W width-6 SLSQP，call caps 为 32/128。`spectral_heat` 目标额外对照 degree-4 Chebyshev；它在同一 fit/heldout links 上用线性最小二乘拟合，不与非线性 SLSQP 匹配 calls/walltime。图把近 1 的 SLSQP 对照与更宽动态范围的 Chebyshev 对照分开。每格 median 的 10,000-resample percentile band 仅描述这组合成生成器下 Monte Carlo 中位数不确定度，没有 coverage calibration，也不是物理置信区间。

结果：panels `240/240/0/0`，fit links `480/480/0/0`，heldout links `480/480/0/0`，solver fits `1920/1920` 返回；566 次达到 call cap 且 optimizer 非 success，全部保留为有限预算观察，没有丢弃。local-environment 六格中，trainable-W 相对 fixed-W width-2 的每格 win fraction 为 `0.30–1.00`（格均值 `0.63`）；对等参数数目 fixed-W width-6 为 `0.30–0.65`（格均值 `0.45`），不支持稳定的 learned-W 优势。spectral-heat 六格相对 width-2 / width-6 的 win fraction 分别为 `0.35–0.50` / `0.50–0.75`。对刻意由谱热核生成的 `spectral_heat` 目标，Chebyshev-4 每格中位 heldout loss 都较低：trainable-W/Chebyshev loss ratio 的 cell median 范围约 `16–8.3×10^6`，六格几何平均约 `4.3×10^3`；所有 cell 的 bootstrap log-ratio lower band 仍大于 0。noise=2% 时中位比降为约 `16–35`，无噪声下差距扩大到约 `7.1×10^4–8.3×10^6`。这说明目标家族与强谱基相匹配时谱基有明显优势；不说明物理 smear 的排名，也不证明相同成本下 Chebyshev 更优。

测试覆盖 seed-plan 均衡/唯一性、bootstrap band 确定性和输入拒绝；本轮 focused `tests/test_optimize_trainable_w_stress.py` **9 passed**。合成输出 hash、图和描述均自包含于报告包。下一步仍需新 gauge-independent DGP 与真实 operator/score evaluator 才能判断 learned smear 的物理能力；先由独立 reviewer 核对合成 loss 是否可作为筛选代理，再取得独立 E-chain D04 reference 和授权后，才能将两项用户选定对照（trainable-W vs 同预算 SLSQP、trainable-W vs degree-4 Chebyshev）接入 production。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读 sealed split、不启动 GPU/QUDA。

### 2026-11-25：D06 percentile hull synthetic coverage pilot 显示欠覆盖

实现 [`d06_bootstrap_coverage_diagnostic.py`](d06_bootstrap_coverage_diagnostic.py)，用已知平稳 Gaussian AR(1) 生成三臂配对 `q_theta(t)`（trainable-W、同预算 SLSQP、degree-4 Chebyshev），以精确 AR(1) 有限样本 `Var(mean)` 作风险比真值。每个外层 circular-block panel 内，D04 风险采用经验 circular-block bootstrap 的解析无限内抽样矩；外层再重抽 L=2/5/10 的配置块，构造 comparator/trainable-W 风险比及每长度 0.025 lower quantile，取 hull 最低值，同时评估 F=2 familywise coverage。已分别做 40/60/100 配置、phi=0/0.4/0.8 的 1,000-draw pilot，以及 `(n=60, phi=0.8)` 的合同 10,000 draws 复核：全量表、Wilson Monte Carlo 区间、分长度诊断与 denominator 见[样本量敏感度报告 v7](../../results/optimize_gaussian/d06_percentile_hull_coverage_cpu_20261125_v7/README.md)及[10,000-draw 欠覆盖复核 v8](../../results/optimize_gaussian/d06_percentile_hull_coverage_cpu_20261125_v8/README.md)。两包的 artifact hashes 和模拟脚本 hash 均匹配。

结果**不支持将当前 bootstrap percentile hull 当作已校准推断**：每格 250 个 simulated panels，P/V/F/A=`250/250/0/0`。`n=60` 的 F=2 joint coverage 在 phi=0、0.4、0.8 分别为 `95.6% [92.3%,97.5%]`、`91.6% [87.5%,94.4%]`、`75.6% [69.9%,80.5%]`；phi=0.8 时 n=40/100 也仅 `79.2% [73.7%,83.8%]` / `78.8% [73.3%,83.4%]`。合同 10,000 outer draws 的 n=60、phi=0.8 复核仍为 `76.4% [70.8%,81.2%]`；SLSQP/Chebyshev 的 marginal lower-bound coverage 为 `86.8%` / `85.6%`，都低于单比较 97.5% 目标。L=2/5/10 的 F=2 coverage 分别为 `64.4% / 72.0% / 76.0%`，最低值 hull 只小幅改善到 76.4%。因此该欠覆盖不是把 outer draws 从 1,000 增到 10,000 就能消除的本模拟现象。

解释边界：这证明的是**本报告具体的嵌套 block-bootstrap 实现**在所选 AR(1) 生成器/风险真值下欠覆盖；它不是实际 gauge 链的 phi 估计，也不能自动否定未来不同的 production estimator。但它足以让 D06 percentile 规则保持 `UNCALIBRATED/NOT_READY`，即使数组 reducer 算术正确也不能报告确认性 PASS。继续工作应保留同一 D04 风险比 estimand、F=2 alpha 与 r_star，对更长 block / studentized 或经偏差校准的区间做事前比较，扩展 MC 误差预算并让独立统计审阅者确认风险真值/嵌套算法；只有在已知 AR(1)、强尾/方差差异及配对相关情景下均恢复名义覆盖后，才把所选方法接入真实 evaluator。不得用本模拟调参后直接读取 sealed IDs。

### 2026-11-25：D06 配对 influence-HAC 候选与全网格覆盖诊断

为同一 `D04` 风险比写出有限 `L` empirical-risk 的解析 influence，并构造配对比值 Newey–West/Bartlett 单侧下界；HAC 方差的带宽 `2/5/10/20/30` 与 D04 `L=2/5/10` 全部取最低下界。先在和 v8 相同的 250 个 `(n=60, phi=0.8)` 面板、相同随机种子上，用 10,000-draw percentile hull 作同样本比较，见[定向比较 v4](../../results/optimize_gaussian/d06_hac_coverage_cpu_20261125_v4/README.md)：percentile 与 HAC 的 F=2 覆盖率为 `76.4%` 与 `93.2%`；HAC-minus-percentile 配对差 `+16.8 pp`，面板 bootstrap 95% 区间 `[+12.0,+21.6] pp`。HAC 的自身 Wilson 95% 蒙特卡洛区间为 `[89.4%,95.7%]`，未证明达到 95% familywise target。

随后扩展到已归档的 `n=40/60/100 × phi=0/0.4/0.8` 网格，每 cell 250 面板，同种面板同时对比 HAC 与 1,000-draw percentile hull，图文和全量配对变化见[九格覆盖报告 v2](../../results/optimize_gaussian/d06_hac_grid_coverage_cpu_20261125_v2/README.md)。HAC F=2 覆盖率按 `phi=(0,0.4,0.8)` 分别为：`n=40: 98.4%,97.6%,95.2%`；`n=60: 94.4%,96.8%,94.4%`；`n=100: 90.0%,90.8%,82.8%`。相对 percentile 的 familywise 配对变化分别为 `+3.2,+8.0,+16.0 pp`、`−1.2,+5.2,+18.8 pp`、`−4.8,−2.4,+4.0 pp`。每格 P/V/F/A=`250/250/0/0`。因此 HAC 在部分中高相关 cell 改善明显，但在 `n=100` 各 cell 和 `n=60,phi=0` 没有改善；它不是全网格稳定校准的替代方法。

解析风险梯度通过逐配置有限差分核对，新增 HAC/grid 汇总测试 5 项；本报告仍是 Gaussian AR(1) 合成方法比较。全网格 percentile 基线只有每长度 1,000 draws，目标合同为 10,000；HAC 又依赖未被证明的渐近线性化、弱依赖与矩条件，当前没有 heavy-tail、非平稳、D04 reference-fit 不确定度或 optimizer failure 覆盖。故 D06 继续 `UNCALIBRATED/NOT_READY`。后续应冻结更广 DGP 与 Monte Carlo 停止规则，比较 studentized / bias-corrected / conservative ratio bounds，并由独立统计审阅者复核后，才考虑真实 evaluator 接线；不能根据这 9 格选出最优带宽，也不读 sealed IDs。

### 2026-11-25 D06 HAC 对比反演（Fieller-style）未修复欠覆盖

新增 [`d06_hac_fieller_diagnostic.py`](d06_hac_fieller_diagnostic.py)：把 `R_comparator/r - R_trainableW` 的 HAC-studentized 单侧检验直接对 `r` 反演，构造风险比下界；同一套输入上与 influence-ratio delta HAC 对照，保留 `L=2/5/10`、bandwidth `2/5/10/20/30` 的下界 hull 与 `F=2` familywise rule。精确有限样本风险真值来自高斯 AR(1)、有限四阶矩 Student-t5 AR(1)、period-2 异方差 AR(1)；另外扫描配置相关 `phi=0/0.4/0.8`、cross-arm common loading `0/0.8`、`n=40/60/100`，每 cell 1,000 个独立面板。报告含逐 cell Wilson Monte Carlo 区间、两种方法 coverage/release 图、raw paired panels、协议和哈希，见[图文 stress v1](../../results/optimize_gaussian/d06_hac_fieller_stress_cpu_20261125_v1/README.md)。分母 `54,000/54,000/0/0`；名义 95% coverage 的 MCSE 约 `0.0069`。

结果未支持 Fieller-style 反演作为替代：全部 54 个 cell 中，ratio-delta 的 familywise coverage Wilson 下界在 `15/54` 个 cell 达到 `0.95`，contrast-inversion 在 `1/54` 个 cell 达到；**两者都没有达到全网格要求**。跨每个 DGP 的等权平均 family coverage，ratio-delta / contrast-inversion 分别是 Gaussian `0.9424/0.9143`、Student-t5 `0.9447/0.9138`、periodic volatility `0.9409/0.9119`；各 DGP 的最差 cell 约为 `0.882–0.894` 与 `0.822–0.849`。Fieller-style 有略高 release rate，但与更差 coverage 同时出现，不能解释为检出能力提高。结论仅限这组已声明风险定义与 DGP；没有包括 D04 reference-fit uncertainty、mean drift、solver failures 或 lattice 数据。新增方法测试 **7 passed**；本 checkout `tests/test_optimize*.py` 总计 **88 passed**。

下一步不要把 ratio-delta 或 contrast inversion 接入确认 evaluator。现已对**不同的 bounded block-risk estimand**实现并压力测试有限样本界，见本文件末尾；它只在 independent macroblocks 假设下有效，未替代当前 D04/D06 合同。需要独立审阅后决定是否版本化为新 estimand，并先取得独立 block 或有效依赖校正凭据；否则维持 `ABSTAIN/NOT_READY`。之后仍需同预算 SLSQP 与 degree-4 Chebyshev 同时保留，真实 trainable-W、reference-fit 传播及盲测 gate 不因 CPU 诊断而改变。

### 2026-11-25：D04/D06 风险统计量的 fail-closed CPU reducer

新增 [`risk_statistics.py`](risk_statistics.py)，将已选择的 D04/D06 公式做成纯数组 reducer：D04 按 `t=(2,3,4,5)`、`ddof=1` 计算每时刻 `Var_boot(q)+[E_boot(q)-1]^2` 并取平均；缺 draw、NaN/Inf 或 draw 数不足时保留计划分母并返回 `risk=null`。D06 固定 `F=2` 的每比较 `alpha=0.025`、`r_star=10/9`、`L=(2,5,10)`，要求 comparator/trainable-W 每个长度的风险 draw ID 一一相同且唯一，风险严格正；使用 linear 0.025 quantile 并对三种长度取最低值。任一配对缺失、零风险、非有限或除法溢出均 `ABSTAIN`；不丢弃坏 draw、不补 epsilon、不生成物理分数。

可复算文字诊断见 [`d04_d06_risk_statistics_cpu_20261125_v4`](../../results/optimize_gaussian/d04_d06_risk_statistics_cpu_20261125_v4/README.md)：D04 手算 fixture 分母 `3/3/0/0`、风险 `0.784722222`；D06 三个四-draw synthetic fixture 分别展示阈值通过、未通过、零风险弃权，缺失/无效例保留 `12/11/1/0`。report JSON 绑定 reducer 和研究合同源码 SHA-256，artifact hashes 完整。`draft_plan_20261125_v6` 已把 reducer 加入 no-launch RunSpec 草案的源码依赖映射；该草案仍为 `DRAFT_NO_LAUNCH`，物理门 `5/0/0/5`，输入分母 `0/0/0/0`。

**此项完成的是统计公式的数组层实现和失败处理，不是 bootstrap 实施或校准：**外层按 block length 的 paired configuration 重抽样、每个外层 draw 内 D04 `q` 分布、参考拟合不确定性传播、draw ID 的配置来源证明、真实 evaluator/RunSpec 接线仍未做。纯统计 helper 现有 4 项 synthetic coverage tests 加四 draw arithmetic fixture，不能取代上段所示欠覆盖；正式确认仍需校准后的区间方法及真实合同 10,000 draws。加入影响函数梯度与九格覆盖汇总后，当前整个 Optimize 测试文件集 `tests/test_optimize*.py` 为 **81 passed**（CPU only）。

下一步：percentile hull 与 influence-HAC 都已在部分指定 AR(1) cell 中显示欠覆盖；先冻结涵盖强尾、异方差、跨臂相关、reference-fit 传播的校准网格、MCSE/停止门与 complete denominator，再比较 studentized、偏差校正和保守风险比界。独立统计审阅者需复核风险真值和区间实现。接入当前 task-specific trainable-W、同预算 SLSQP 与 degree-4 Chebyshev 三臂前，先交 CPU fixture 与 coverage 图/表，再申请 production/GPU。当前没有合格 D04 reference 或生产数据授权，因此任何中间结果继续 `diagnostic_only`、`physical_score=null`；不读 sealed IDs。

### 2026-11-25 本 checkout 的 TaskSpec/RunSpec 接线审计

新增 [`draft_plan.py`](draft_plan.py) 将已选 D04/D06/D11 默认值传入 `core.specs.task_spec` 和 `core.specs.run_spec`，生成了[数据-free 草案和文字数据流](../../results/optimize_gaussian/draft_plan_20261125_v2/README.md)（旧 v1 保留为历史快照）。合同及源码 SHA-256 已绑定；只登记已开放的 D0–59 fit 与 D60–99 development-selection 元数据，没有读取配置字节、生成输入 hash、启动训练或连接 evaluator。schema 计划分母 `1/1/0/0`；五个物理认证阶段 `5/0/0/5`，`launch_allowed=false`、`physical_score=null`。

新增 [`test_optimize_draft_plan.py`](../../tests/test_optimize_draft_plan.py) 锁定这个 no-launch 接线必须保留用户选定的 F=2 两项对照：trainable-W vs 同预算 SLSQP、trainable-W vs 固定 degree-4 Chebyshev 强谱基，并检查 D06 `r_star=10/9`、160-call arm budget、空 data hash、未授权 GPU/production、5 个 physical gate 全部 abstain。新增测试与四个相邻合同/基线测试共 **36 passed**。这是计划结构回归，不是 RunSpec runner 或物理比较。

**重要的分支核验：**上述 builder/runner 源码并非丢失；它们在另一条本地 `dianjun` 分支（快照 `54f0e97`），但没有进入 PR #6 checkout。只读检查发现那条分支的 `train.py::main` 用 `model_space(p, seed)` 生成固定随机 `W`，训练/优化的是 `theta`，所以并非当前 primary 的 trainable-W；其旧 `protocol.json` 还硬编码旧单态 `m0`，并采用已观察的旧 `fit/dev_val/test` 切分。直接复制它会把旧 estimator/reference 和非 trainable-W runner 带入新合同。故本轮不整支合并、不启动它；新模块只完成通用 schema 的计划层接线，不是生产 RunSpec，也不关闭 worker 集成项。后续若继续接线，应从 `trainable_w.py` 与当前 D04/D06/D11 出发，选择性复用经审查的 worker/hard-timeout 基础设施，重做 task-specific runner 和产物回执，再用独立 CPU fixture 验证。执行前仍须有独立 E-chain reference、production evaluator/operator review、完整且已授权的输入 manifest。不要把本草案的 `validation` 键误读成最终 blind confirmation。

文字流程：`research_contract + 源码 -> SHA-256 -> 通用 TaskSpec/RunSpec -> 空数据 hash + 无 runner + 无授权 -> launch_allowed=false -> 五个物理阶段 abstained`。

### 2026-11-25 最新交接：F=2、D04/D06/D11 默认值已给出；生产证据门仍未通过

用户已确定主比较保留两个 estimand 对照（`F=2`）：trainable-W 对同预算 SLSQP、以及 trainable-W 对固定强谱基。用户随后要求由执行者自行提出缺失规则。以下工作默认已写入 [`research_contract_v1.json`](research_contract_v1.json)，状态仍是 `DRAFT_NOT_READY` / `METHOD_DEFAULTS_SELECTED_EVIDENCE_NOT_READY`；它们是供独立审阅的明确提案，不是外部 reviewer 批准，也不表示 production 或 GPU 授权。旧段落中“等待用户给 D04/D06/D11 数值”的要求均由本节替代。

- **D04 reference / risk：**目标提案为 S16T16、quenched Wilson、`κ=0.14` 的零动量价夸克 isovector pseudoscalar 能量，单位 `a_t m_pi`；以独立 E-chain 作 reference。reference 采用候选盲的 joint two-state PP(`n=0,8,16`)+local A4P spectral fit，主窗 `[3,8]`，检查 `tmin=2,3,4` 及 2/3-state；PP even fold、A4P odd fold、shared states、diagonal shrinkage 0.25、eigenvalue floor `1e-10`，所有 arms 共用窗口、协方差、blocks 和 reference draws。风险为 `qθ(t)=Cθ(t)/(Aθ f0(t))`，`Rθ=mean_{t=2..5}[Var_boot(qθ(t))+|E_boot(qθ(t))-1|²]`，振幅窗 `[6,8]`。候选 gate 为相对质量误差 `≤0.05`、`p≥0.01`、PP/A4P 与窗口/模型位移 `≤2.5` paired SE、无边界命中。E-chain correlator receipt、拟合结果和独立 review receipt 均为空；因此 D04 仍未实测。
- **D06 最小效应：**提案 `r_star=10/9=1.111111…`，定义 `ρ=R_comparator/R_trainableW`，要求至少 10% 风险下降；两项比较共用 one-sided `α=0.05`，Bonferroni 每项 `0.025`，10,000 paired block-bootstrap draws，主 block length 5、敏感度 2/10。三种 block length 区间的 hull 下界都必须大于 `r_star`；零风险或比值无定义则 `ABSTAIN_RATIO_UNDEFINED`，不得加 epsilon。
- **D11 强谱臂：**提案为 degree-4 Bernstein/Chebyshev 家族。对周期三维、等权、unitary 3×3 links，`H=Σ_i(T_i+T_i†−2I)`，`spec(H)⊂[-12,0]`，`y=I+H/12∈[0,1]`；这里 U(3) unitarity 足以证明谱界，真实 QCD production 仍需独立 SU(3) provenance/determinant 收据。`P4(y)=Σ_i b_i C(4,i)y^i(1−y)^(4−i)`，`0≤b0≤…≤b4=1`，故 `0≤P4≤1`、单调，且谱端点 `P4(y=1)=1`；这不表示任意 gauge 场都有 `H=0` 本征态。共同外层为未逐步归一化的 `G²P4(H)G²`，`G=I+0.10Σ_i(T_i+T_i†)=1.6I+0.1H`，`spec(G)⊂[0.4,1.6]`；`6.5536=1.6^4` 仅在存在 `H=0` 本征态时才是该态响应，不是配置级归一化因子。合同拒绝非幺正 links、错误形状/边界、非有限值和不可行控制点；D11 独立 review 仍为空。
- **预算提案：**每臂单一预注册起点，最多 160 objective/gradient calls；训练、setup、solve、inference、I/O、失败恢复和 total walltime 都须计账，目前真实秒数与 instance/fit/heldout/seed hashes 为空，amortization task count 暂按 1。

**已归档的图文诊断及可支持结论：**

### 2026-11-25：D11 与实际 hopping / Clenshaw 实现的合同交叉审计

源代码和代数交叉审计见[报告](../../results/optimize_gaussian/d11_operator_contract_audit_20261125_v1/README.md)：planned/valid/failed/abstained=`9/7/0/2`。七项在当前周期 `(z,y,x)` 存储、`(x,y,z)` 方向索引、成对 Hermitian hopping、unitary links 谱界、Chebyshev 标度、Bernstein 正性及共同 Gaussian sandwich 上一致；两项 abstain 是物理 QCD SU(3) provenance 尚未单独核验、以及 production objective/RunSpec 未接通。报告绑定 `research_contract_v1.json`、`contract.py`、`candidate_contract.py`、`features.py`、`kernels.py`、`chebyshev_baseline.py` 和 `trainable_w.py` 的 hash。审计中发现并修订了旧措辞：U(3) 已足够支撑数学谱界，但 CPU helper 只验 `U†U≈I`；此外 `y=1` 是谱上端点，不保证为某个实际 gauge operator 的本征值。

同一更正已同步至 `research_contract_v1.json`、`contract.py`、candidate adapter 及 [约束谱基报告 v4](../../results/optimize_gaussian/chebyshev_constrained_baseline_20261125_v4/README.md)；[contract diagnostic v3](../../results/optimize_gaussian/contract_diagnostic_20261125_v3/README.md) 和 [candidate contract v6](../../results/optimize_gaussian/framework_candidate_contract_20261125_v6/README.md) 也由当前源重建。强谱方法合同现把零模因子写为条件项。所有都仍是 CPU/结构证据，不是物理比较。

1. [`trainable_w_stress_20261123_v4`](../../results/optimize_gaussian/trainable_w_stress_20261123_v4/README.md)含 paired heldout-loss 图、预算收敛图、conditioning/baseline 图和完整失败分母：36/36 synthetic panels、288/288 solver runs 返回，93 次到达预算上限且 solver 报 non-success，未排除样本。local-environment 的 6 个 cell 中 joint-W 的 cell median 都优于固定 width-2，但 0/6 优于等参数数目的固定 width-6；spectral-heat 的 paired cell medians 接近 1。样本只是每格 3 个 synthetic panels，不能推断总体或物理排序，也没有使用 D04 risk。
2. [`trainable_w_meta_init_20261123_v5`](../../results/optimize_gaussian/trainable_w_meta_init_20261123_v5/README.md)含训练/评估数据流图与成本诊断：12 个训练 panel、12 个独立评估 panel，108/108 solver runs 返回。学习得到的 warm start 仍与 SLSQP 联用；在该窄 synthetic 分布，10%/1% 初始拟合损失目标的 online calls 均值为 3.58/4.25，对 cold SLSQP 的 4.58/6.92；将 192 panel-equivalent 训练/诊断成本计入后，算术 break-even 是 K=193/73。它不是 learned-smear 优于物理 SLSQP 或强谱基的证据，也没有可比生产 walltime。
3. [`chebyshev_constrained_baseline_20261125_v4`](../../results/optimize_gaussian/chebyshev_constrained_baseline_20261125_v4/README.md)给出约束推导、响应图、dense/matrix-free 路径和 bounded-call SLSQP helper；只做 illustrative controls，objective fit 分母为 `0/0/0/0`，尚未接 `train.main` 或生产 evaluator。[`framework_candidate_contract_20261125_v6`](../../results/optimize_gaussian/framework_candidate_contract_20261125_v6/README.md)只是 schema flow，物理五阶段均 abstain（`5/0/0/5`）。旧的 unconstrained Chebyshev 三面板 positivity 图不证明新约束拟合在 production operator 上的数值稳定性。

**下一位 agent 的具体工作：**先按实际 `kernels.py` 与生产字段逐项复核 `H` 的维度/shift/边界、link unitarity、source 与 `a_t mπ` 约定，并由独立 reviewer 签署 D04/D11 合同；不一致则发新版本合同并保留旧快照。之后把合同接入真实 `RunSpec` / `train.main`，生成 hash-bound run plan 和 fail-closed physical `RunState`，交付图或文字数据流及 planned/valid/failed/abstained 分母。等 E-chain reference receipt 和数据授权到位后，先跑固定预算 CPU dry-run，再申请独立 GPU/QUDA smoke，最终才可做同配对的两项比较与盲测；报告须同时给风险区间、calls/time best-so-far、分项 walltime、residual/KKT、失败样本和成本摊销。任何一步未满足时维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读 gap/validation/sealed IDs。

### 2026-11-22 历史交接：F=2 与 degree-4 候选（下文早期 D04/D06 未定表述已被上方 2026-11-25 提案替代）

### 2026-11-21 完整性复核：保留 TODO

**历史边界确认（2026-11-21，已由上方2026-11-22 handoff细化）：**用户要求维持 `NOT_READY/UNCERTIFIED` 与数据封存状态。已选定的确认性对照仍为 trainable-W vs 同预算 SLSQP、trainable-W vs 固定强谱基（F=2）；D04 reference、D06 `r_star` 与生产阈值不代填。当前可完成的D11与C1/C2接口/文档一致性审计已完成；在研究值、物理reference与预算获审阅前，无需继续扩CPU toys或接入生产入口。不运行GPU/QUDA、不读gap/validation/sealed IDs、不生成物理score。

**实现状态：CPU parameterization prototype completed / production integration and physics comparison still NOT_RUN。**
隔离的 [`trainable_w.py`](trainable_w.py) 已实现共享实W/v/c、空间中心化与现有Hermitian hopping kernel的解析梯度训练；
[图文诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/trainable_w_cpu_prototype_20261121/README.md)保留独立synthetic teacher、4 fit/3 heldout links、逐例误差/完整trace与失败分母。
新增测试 **9 passed**，相邻feature/kernel聚焦 **7 passed, 48 deselected**；覆盖梯度、实际W更新、gauge与48个含反向link-anchor处理的cubic/parity变换。
它仅是coefficient-fit原型，不是gauge-ensemble physics risk、不比较SLSQP，也不改变生产train.py或研究者TBD；TODO仍须保留。

**2026-11-21 历史交接（已由上方 2026-11-22 状态更新）：**D04 reference 与 D06 最小效应的可审阅备选表、D11 degree-4 candidate 和共享objective/预算流程现已列在[研究决策单](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_decision_review_20261121.md)与[`protocol_freeze_draft.md` §7](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_freeze_draft.md)。不重复起草；研究值仍未冻结，后续 agent 只按上方指令检查其与当前CPU算符接口的一致性。

当前核心问题仍未完成：真实生产数据上的 trainable-$W$ / learned initializer 与 Gaussian、同预算 SLSQP、强谱基的盲测尚未运行，P3 生产 2×2 也未运行，因此本文件不能删除。真实 D 链 point-propagator 输入、trajectory identity 和 residual 已由 adapter 100/100 核验；这只关闭输入集成，不等于重新采样模型 metadata、训练 learned $W$ 或完成生产 score。关于包 B 覆盖事故的报告已对照[`cpu_next_package_b/README.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_next_package_b/README.md)：`unified_v1/` 曾被同名输出覆盖，旧 fold 未纳入 Git 且该目录无法从当前仓库恢复；这是仓库内可恢复性的结论，不排除外部备份；不要重复本地恢复搜索。旧比值 1.719/2.014/0.810 仍作为三折描述值保留在[任务README](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/README.md)与[包B报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_next_package_b/README.md)，其 reference gate 三折均失败且 fold 间不构成独立误差估计；它们只是历史说明，不是可复现的新 artifact 或当前方法排名。**历史全仓 CPU suite** 为 **274 passed, 1 skipped, 1 warning**（2026-11-20，`PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -q -p no:cacheprovider -rs`）；同一历史快照的 Optimize 主测试文件为 **53 passed**、solver contract 为 **11 passed**。这不是当前源码下的全仓复跑。本轮已有较新的 Optimize 六模块定向 CPU suite **113 passed**（含 solver contract 当前 **13 passed**），以及 worker receipt focused **24 passed**、standalone hard-timeout **9 passed**；这些 pytest 主要使用隔离 CPU fixture，不证明 production 训练或 GPU/QUDA 中断安全。另见下方 synthetic `train.main` 子进程诊断，它只验证 CPU 控制流，不代表真实输入或物理比较。

**当前完整 CPU/GPU-free suite（2026-11-22）**：在 matrix-free Chebyshev/sandwich 更新后的工作树运行 `PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -q -p no:cacheprovider -rs`，最终 **418 passed, 1 skipped, 1 warning**。跳过项是缺少 CuPy 的 stout parity test；warning 是 Wilson projection rejection 测试触发的 `RuntimeWarning`。这证明当前 CPU 路径的回归通过，不证明 QUDA/GPU 执行、reference validity 或物理结论。2026-11-21 的385 passed及本次增量前的413/415/417均为历史快照。

另一个已完成的 CPU 算符级桥接诊断见[报告与图](trainable_w_operator_cpu_20261121_final/README.md)：36/36 optimizer runs 均有收据，有限差分梯度误差最大约 `1.23e-11`，压缩与直接目标差最大约 `1.67e-16`；在该 heat-kernel 合成目标和三个小 panel 上，没有稳定的 trainable-$W$ 优势，degree-4 Chebyshev 谱基误差更低。此结果是条件性负诊断，不是生产排序；不要再扩相同目标/标签来替代冻结物理目标、reference 和确认性比较族。

复核结论：包 B 覆盖事故与 README 记录相符，但“当前 Git 无法恢复”只限定于仓库内，不排除外部备份。剩余事项也不能笼统写成“都需要 GPU”：RunSpec 与 `train.optimize` 的 solver gate CPU 接线已有独立测试闭环；待冻结的是研究者决策阈值、估计目标、成本边界及统计规则，并需将训练产物 receipt 带入真实 RunSpec/worker 审查。真实训练、metadata 复采、生产 2×2 与未观察 blind comparison需要相应生产输入、GPU 和 split 授权。任何 CPU 完成项都不替代真实 learned-$W$ 是否优于 SLSQP / 强谱基这一主问题。

**本次裁决与下一工作边界：**“所有未做项均需 GPU / 授权”不成立：研究决策选项和若干CPU接口检查已在封存下完成，但研究者要求保持 `NOT_READY/UNCERTIFIED`，因此不把TBD写入生产协议。C2/C3样本量警示属于Pion的不同模拟设计，不应用来汇总Optimize的C2/C3或物理证据。D04/D06仍是物理研究决策；D11候选与C1/C2接口一致性审计已完成。下一步要等物理reference、`r_star`、Chebyshev算符/约束和每臂预算获审阅后，才能接入真实 objective / RunSpec / paired production comparison。不要重复synthetic扩样、重建包B旧fold，或在reference gate失败时产生物理分数。若之后获批运行，诊断须含图或可查文字流程、planned/valid/failed/abstained分母及适用边界。

**后续生产阶段的历史开工顺序（当前不执行）：** task-specific [`runspec_builder.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/runspec_builder.py) 的输入绑定、CLI no-launch 和 CPU preflight 已完成；builder→worker 有假 child artifact fixture，也新增了真实 `train.main` 在 worker 子进程中的 synthetic CPU integration（见[图文报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_train_main_supervisor_v2/README.md)）。可审阅的 [`protocol_freeze_draft.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_freeze_draft.md) 把 split/reference 边界与研究者需决定的最小效果、双预算、KKT 和统计门分开；其中的 `TBD` 按用户当前决定继续保持，不在本轮逐项冻结。待这些研究决策后续获审阅、reference可用且单独授权时，才用builder生成no-clobber RunSpec并运行训练/比较。届时所有诊断须有文字说明、身份/状态与适用边界；软件接线或preflight smoke报告数据流/receipt/trace，不伪造paired-risk或物理成本；实际方法对照提供paired CI、calls/time收敛、setup/training/inference/solve/total成本及KKT/residual、超时、失败/弃权分母。

### 2026-11-21：trainable-W 算符目标桥接与强基线负诊断（CPU 完成）

[图文、完整数值和失败分母](trainable_w_operator_cpu_20261121_final/README.md)及[`trainable_w_operator_diagnostic.py`](trainable_w_operator_diagnostic.py)已将目标从同模型族 coefficient labels 推进到完整算符作用量：新合成 SU(3) links 的 trace-normalized heat kernel，周期空间 L=3、完整 color/site identity probes，无随机 probe 误差。它和候选 K 共享空间/边界/trace=dim 约定，但不冻结生产 normalization。3 个独立 panel 各用 3 fit / 3 heldout links；每个 panel 运行 fixed-W width2（3 个拟合标量）、joint-W width2（7 个）与 fixed-W width6（7 个）× SLSQP/L-BFGS-B × 40/160 objective+gradient call cap。后两臂提供相同拟合参数数目的敏感性对照；它们函数族和初始化不同，不能称完全相同 capacity。SLSQP/L-BFGS-B 只作为每一参数化内部的求解器对照。完整36/36求解返回、4个预算截断/solver non-success、无样本排除；独立 fit/heldout links 的 gradient FD 最大差 `1.23e-11`，压缩二次目标与直接矩阵最大差 `1.67e-16`。原有模型测试 **9 passed**。

160-call 时 joint-W heldout relative squared Frobenius error 约 `0.006005–0.006146`，与 fixed width2 的差仅约 `1e-7` 绝对量级或更小。等7参数 fixed width6 在1个 panel略好、2个略差，未得到稳定 W 学习优势。degree4 Chebyshev 同 fit-target 的直接最小二乘误差为 `3.34e-8–2.40e-7`，degree1约 `0.0060`。该目标本来就是谱函数，谱基参数域、identity coefficient 和直接解成本也不同；结果支持这个目标下“扩大算符作用范围比微调单跳系数更有作用”的结构诊断，不能作为普适方法排名、物理 risk 或成本优势。图展示 heldout error、拟合 calls 曲线和等参数配对；原始JSON保存全部trace/参数/KKT连续诊断/失败状态，NPZ和protocol/source snapshot保存实际输入与源码身份。未运行GPU或生产数据，`physical_score=null`。

**接手决策：**不要继续用相同 heat-kernel 或同模型 coefficient labels 扩样争取学习优势。这两个实现门已经完成。若继续真实 learned smear，先冻结物理目标/reference、kernel归一化/正定性与强基线，选择多跳/ Gaussian sandwich/谱+局域修正中的有物理依据的算符族，再按下文生产决策单做训练接线及配对GPU开发。SLSQP和L-BFGS-B在每个模型内比较；模型之间另报告自由参数数、算符范围、setup/training/inference与solve总成本。当前CPU负诊断不解决失败的Pion reference，也不授权读取shared holdout。

### 2026-11-21：真实 `train.main` 在 worker 下的 synthetic CPU integration

[`train_main_supervisor_diagnostic.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/train_main_supervisor_diagnostic.py) 已用一个隔离 worker 子进程实际调用 `train.main`，而不是仅在 builder 生成后用假 child 替换命令。保留真实 SciPy Powell、`train.optimize`、solver contract、protocol hash recheck、RunSpec worker supervision 和 parent artifact receipt；只把 collect/evaluate、risk observable 与 coefficient map 换为固定 synthetic fixture。结果见[报告和 best-so-far 图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_train_main_supervisor_v2/README.md)：worker=`completed`，训练产物 4/4 hash verified，3/3 synthetic inputs identity-verified；Powell success，32 objective calls，KKT diagnostic `computed`，残差约 $2.86\times10^{-19}$。没有初始化 GPU/QUDA，也没有读取 archived/production 数据；协议阈值只供 fixture 走通，全部标 `diagnostic_only` / `physical_score=null`。这关闭的是训练入口—外层 worker—产物 receipt 的合成 CPU 接线缺口，不是 production RunSpec、GPU hard-timeout、learned-$W$ 优势或物理 PASS。

### 2026-11-21 CPU preflight：训练入口支持 hash-bound protocol，生产 RunSpec 仍未闭环

`train.main` 现在接受成对参数 `--protocol PATH --protocol-sha256 SHA256`；子进程读取前重新计算 protocol 原始字节 hash，再解析 JSON。漏传任一参数或 hash 漂移均在准备输出目录、读取测量输入和 GPU 初始化前拒绝。文本数据流为：RunSpec 文件 hash 校验 → child 显式 protocol 路径/hash 再校验 → 新输出路径保护 → 输入/receipt 检查 → 才可能进入训练。新增 `tests/test_optimize_training_protocol.py` 与原 Optimize 主测试合计 **59 passed**；其中 6 项新用例验证正确 hash、错误 hash、参数配对和非 object JSON 拒绝。没有启动训练、读取生产缓存或初始化 GPU。

这关闭的是 protocol 传递/child recheck 的 CPU 接口缺口，不自动形成可运行的生产 RunSpec。worker RunSpec 现可在 `outputs.artifacts` 声明 `results.json`、`manifest.json` 等路径；这些产物可位于训练进程新建的输出目录下，预检只要求最近已有目录祖先存在并拒绝任何已存在目标。只有进程组完全退出且子进程正常结束后，父回执才逐项写入 SHA-256，失败/超时/残留子进程则标 `not_accepted` 且不计算产物 hash，声明产物缺失时为 `incomplete_or_unreadable`。文本数据流是：RunSpec/input hash preflight → frozen protocol child recheck → supervised child → 清理残留进程 → 成功产物逐文件 hash → parent receipt。`tests/test_optimize_hard_timeout.py tests/test_optimize_worker_runspec.py` 本轮 **24 passed**；7 个新增场景覆盖成功 hash 回链（含新建的 training output 目录）、失败产物拒收、成功但缺少产物、预存产物 no-clobber、leader 成功退出但留下子进程时拒绝其产物，以及 artifact 完整度对应的 CLI 退出码。没有启动训练、读取生产缓存或初始化 GPU。solver gate、预算阈值、可中断 GPU/QUDA 语义和物理 reference 仍须分别闭合。

任务专用 [`runspec_builder.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/runspec_builder.py) 从显式 protocol 生成 worker schema v2 spec，推导互斥的 `fit/dev_val/test` 配置ID，绑定 manifests、逐配置 gauge/propagator/sidecar、reference/bootstrap、可选 Pion measurement receipt，以及 Optimize/统计/监督器源码 hash；child argv 绑定 protocol 原始字节 SHA，产物清单覆盖 `results.json`、`manifest.json`、`data.npz` 和各 seed 的 `basis_s*.npz`。新增 `tests/test_optimize_runspec_builder.py::test_built_runspec_crosses_supervisor_boundary_and_hashes_cpu_fixture_outputs`：确认 builder 生成的命令目标为 `tasks.optimize_gaussian.train`、协议路径/hash 成对绑定；随后仅在隔离 fixture 中用假 worker 替换命令，经过真实 `worker_runspec.run_frozen_worker` 完成输入 hash preflight、子进程监督和全部声明产物的 parent hash receipt。builder 测试 **11 passed**；连同 worker RunSpec 测试 **26 passed**。完整的文字数据流与限制见 [CPU preflight 报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/task_runspec_preflight_cpu_v1/README.md)。这个测试没有执行 `train.main`，没有读生产缓存或初始化 GPU；当前 v9 protocol 不可复用作 blind，Pion reference 失败，真实 D 输入与允许运行的阈值/预算方案也未冻结。后续必须用新审阅 protocol 和实际生产输入生成一份新的 RunSpec，并在任何 GPU 启动之前完成 review/authorization；不得把 CPU orchestration fixture 当作训练或授权证据。

本轮定向跨任务复跑（Optimize builder / worker / training protocol / 主测试，Pion 主测试，Wilson force controls）**144 passed in 31.95 s**；该集合验证了本轮相关路径，不等同全仓 CPU suite。

本轮发现并关闭了同类的**代码级覆盖入口**：`unified.py` 原先固定写入已存在的包 B 目录，`train.py` 默认也会写入历史 v9 目录。现在两者都要求新输出路径；`train.py --resume` 只接受 basis 缓存目录，且缓存仍需通过既有 protocol/input identity 检查，包含最终结果或其他文件时一律拒绝。相应回归测试验证拒绝发生在数据读取和 GPU 初始化之前。历史产物未改写。

P3 的 CPU 前置设计与接口诊断已补充到 [`doc/optimize_p3_design.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/doc/optimize_p3_design.md)。在下方“nested solver contract”新增接线之前，generic SearchAdapter 只消费 scalar risk，有限差分 KKT 也仅为 diagnostic-only 观察；两者的历史状态不能当作当前 solver gate。CPU solver gate 后续已按显式 protocol 接入 `train.optimize`，但 P3 方案仍未冻结，改善阈值、样本数/功效、multiplicity、abstain 与成本限制都待研究者确定。当前接线证据与边界见新增 CPU 接线报告，不等于 production 收敛/物理门。

### 2026-11-20 Powell 只记录 receipt：CPU 通过，生产 gate 未实现

`train.optimize()` 在保留原 `risk/theta/nfit`、loss、Powell 选项和 dev-val 选优的基础上，新增 `optimizer_receipt`，
在新运行的每个 grid 点与 best 中保存原 success/status/message、nfev/nit、自计 objective calls、elapsed、
精确边界命中/越界索引及非有限状态。字段表和文字流程见 [`P3 设计 §9`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/doc/optimize_p3_design.md)。
新增四个 focused cases **4 passed, 36 deselected**，仅用固定微型输入、受控 optimizer 状态和 pytest 临时目录；没有 GPU、
生产数据读取、synthetic 扩样或历史结果修改。该实现是 `diagnostic_only` 的可观测性增强，不拒绝 optimizer 的有限失败结果，
也不实施 KKT/residual/逐臂ID/walltime 门槛。当前 main 为 optimizer/loss 异常增加下述失败收据，但仍原样传播异常。

receipt 现另含 `objective_trace`：每次正常完成 objective 调用的 index、elapsed、原 loss value/finite 与 finite-only
best-so-far（首个有限值前 null；非有限原值以明确字符串编码，但返回给 Powell 的 loss 不变）。新 run 可以据此画 calls/time
两套 best-so-far 图；历史 run 没有 trace，只有之后授权的新目录重跑才能得到新轨迹，禁止反推或回填旧记录。
trace/异常 focused tests **7 passed, 36 deselected**；包含 mixed NaN/±Inf/finite、单调best-so-far、原返回保持与
`scipy.minimize`/loss 异常原样传播。本轮另复跑完整 task 文件 `tests/test_optimize_gaussian.py`，**47 passed**；
连同 Pion / Wilson 任务的全仓 suite 为 **222 passed, 1 skipped, 1 warning**。
正常 receipt 记录 optimizer 返回；当前新增的 failure receipt 另记录异常，不返回 partial fit。

### 2026-11-20 Powell 盒约束 KKT 诊断（CPU，不是 gate）

每个正常 optimizer 返回后，receipt 现在独立记录 `box_kkt_diagnostic`：对 `risk + L2` 在最终theta处做相对步长
`1e-5*max(1,|theta_i|)` 的有限差分；内部用central、靠近下/上界用forward/backward；保存活动索引、梯度、原单位与缩放后的KKT violation、
探针调用数/时间。探针调用不记入Powell trace，避免best-so-far被诊断点改变；不影响 risk/theta/nfit、选择或结果门。
非法点、探针异常、非有限值和退化区间均有状态，`threshold=null`，不会因诊断失败拒绝候选。因为风险函数可能非光滑且有限差分依赖步长，
它不是严格KKT证明，也不是QUDA residual；production gate、solver停止/弃权阈值、双预算hard stop仍未实现。

定向测试覆盖内部二次目标、下/上界KKT符号、违反边界条件、非有限和异常探针；`tests/test_optimize_gaussian.py` 全文件 **53 passed**。
这些是CPU接口/受控数学验证；没有真实GPU、生产训练、walltime benchmark或物理score。

### 2026-11-20 optimizer/loss 异常的原子失败收据

main 在经输出保护的新/仅 basis 未完成目录内，为每次 optimize 绑定协议/代码 hash、seed/lam2 和此前完成 grid。
minimize/loss 抛异常时将已完成 objective_trace、进入/完成计数、耗时、异常类型/消息与上述身份原子写入
`optimizer_failure.json`（`diagnostic_only`，physical_score=null），再重抛**原异常对象**；不返回 partial fit、不继续选优或test。
同目录临时JSON完成并fsync后用no-clobber hard-link发布，已有failure文件和已完成结果目录均拒绝覆盖。
写盘失败会给原异常附加原因后继续抛原异常，临时文件清理；IO失败时不能保证有收据。直接调用 optimize 而未提供run context不写收据。
覆盖仅为 minimize/loss 的 Exception；输入/collect/GPU/dev-val/test/进程中断不在本项覆盖内，不能称为全部失败覆盖。
字段/状态表见 [`P3 设计 §9`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/doc/optimize_p3_design.md)。历史结果未修改，新执行必须重新绑定当前源码hash。
失败/正常receipt相关定向测试 **11 passed, 36 deselected**；与原预算/配对/输入残差/cache/manifest 检查合并为
**24 passed, 23 deselected**。全部使用固定微型输入、模拟optimizer与pytest临时目录，无GPU、生产/holdout读取或benchmark扩样。

下一位 agent 先按 P3 待冻结参数表与研究者确定收敛/截断/弃权与双预算口径，再把已接入的 nested contract receipt 纳入真实 RunSpec/parent receipt 与结果审查；
不得从 `success=True` 或字段齐全推断物理通过。train.py 改动后旧 adapter/provenance 的冻结 source hash 仅代表历史代码；
新执行须绑定当前 hash，不能回写旧收据来制造当前版本的集成证据。真实 trainable-W/initializer、P3 生产 2×2 和盲测仍为 `NOT_RUN`，TODO 保留。

下一位 agent 先完成真实测量前的 protocol / feature / objective / 双预算 / source-sink / residual 门槛冻结，并生成绑定输入、代码、环境与设备的 RunSpec 和 receipt；为 D 链 0–99 复用已核验 point-propagator 时先冻结 Optimize RunSpec，再执行 P3 2×2 和真实学习型 smear 对照；不得重做相同 inversion。交付必须包括 paired-risk 区间图、best-so-far 收敛图、walltime 与训练摊销图、KKT/residual 和失败表，以及解释样本、预算截断和适用边界的文字报告。现有 CPU synthetic 路线已有诊断，不得只更换 seed 重复扩样来替代物理比较。

### 2026-11-20 receipt adapter 的真实输入集成通过

新 adapter 已在远端把真实 Pion NPZ/provenance 与实际 D-chain gauge/propagator cache 一起送入 `train.validate_inputs`：[报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/d_chain_propagator_adapter_20261120/README.md)和[汇总收据](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/d_chain_propagator_adapter_20261120/adapter_check.json)显示 **100/100 verified、0 failure、100 个非空 trajectory ID**；最大 residual `9.99751e-11`。`adapter_check.json` 不保存逐 ID 成功明细，其 `trajectory_join_count` 仅统计非空 trajectory 字段；实际 trajectory 与 HMC manifest 的等值 join 由独立的[propagator reuse audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/d_chain_propagator_reuse_audit_20261120/README.md)核验。两份证据合并支持 D0–99 cache 身份与残差可复用；不能把 HMC crosswalk 归功于 adapter 单项。显式绑定的 receipt 对缺配置、缺 residual/trajectory 字段 fail closed；相关聚焦单测 **2 passed**。本验证不包含模型训练、P3 2×2、物理 score 或盲测。

### 2026-11-20 D 链 propagator 复用审计：输入可用，score 仍被 reference 阻断

Pion D development 已产生 IDs 0–99 的 point-source propagator 缓存。只读复用审计[报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/d_chain_propagator_reuse_audit_20261120/README.md)核验 100/100 `.npy` 字节 SHA、100/100 gauge SHA 与 HMC manifest、trajectory join、`complex128`、geometry `16^4`、source `[0,0,0,0]`、boundary `-1`、`kappa=0.14`、tolerance `1e-10`、maxiter `10000`；最大记录 residual 为 `9.99751e-11`。Optimize 的 fit IDs 0–59 / development IDs 60–99 可避免重复 point inversion；新 RunSpec 仍须绑定这些 cache hashes 与 Pion generation/provenance。cache JSON 未写 residual 字段；`train.validate_inputs` 现支持由显式协议绑定 Pion NPZ / provenance 的 SHA、generation 和 protocol hash，并从 provenance 取每配置 residual。聚焦回归为 **2 passed**，真实 D0–99 adapter 集成为 **100/100 PASS**。这还不是 Optimize-specific RunSpec、训练 receipt 或得分，未改写 cache 或 Pion 结果。

**当前不可做物理 score**：Pion D development single-cosh reference gate FAIL，后续两态诊断也发现晚时间窗 excited mass 命中上界。Optimize 若继续用旧 `m0` 或该失败 reference，风险数字只能标为 `diagnostic_only`，不得作为 learned-smear 优势。先定义可验证的新 reference protocol，再冻结 Optimize-specific RunSpec、feature、objective、score、双预算和代码 hash；不访问任何 blind ID。D IDs 100–139 为 embargo/gap，140–199 仍是三任务共享封存区。

### 2026-11-20 本地续查：生产对照需要新的执行环境与 blind IDs

当前桌面无 CuPy、PyQUDA、mpi4py、torch 或本地 raw gauge 副本；Kunshan DCU 已成功完成两条新 HMC 链。2026-11-20 live audit 核验旧500个 NERSC 文件与各自 manifest 500/500匹配，且 `S16T16`/B/C 重叠 payload逐ID相同，B/C不能作为独立blind ensemble。新 `S16T16D` 数据在远端有200个manifest绑定配置；HMC receipt/逐轨迹和200/200 payload hash诊断保存在[主链报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_production_20261120/diagnostic/README.md)。原始 gauge bytes 未复制到桌面；Pion D0–99 point propagator cache 已在远端生成并核验 100/100，Optimize receipt adapter 对实际100个ID集成 **PASS**，因此这些 fit/development ID 不需重做 inversion；独立 Optimize RunSpec / optimizer receipt 仍未生成。v9旧90个 gauge hashes可核验，但propagator原始字节和运行/设备receipt仍缺。P3 2×2、trainable-$W$ 与真实 held-out比较尚未运行；无需再找已存在的 gauge bytes，也不要重跑同一 synthetic generator。

审计基线：2026-11-20 当前工作树；此前全套 CPU / GPU-free 测试为161 passed；输出保护改动后复跑 `python3 -B -m pytest -q -rs` 得 **170 passed, 1 skipped, 1 warning**。唯一跳过项是本机缺少 CuPy 的 stout parity test；warning 是已知 Wilson projection rejection `RuntimeWarning`。CPU 包 A–D 与 C 收敛审计已有实现和诊断；本文件保留，
因为关键研究问题——**学习型 smear 是否能在独立物理数据上超过 SLSQP 与更强算子基线**——仍未回答。

### 2026-11-20 新 HMC 链完成，Optimize 生产比较尚未运行

Kunshan job **128526595** 的 `S16T16D` 链已完成1396条轨迹、400条热化、996条生产，200个保存配置的payload hash 200/200验证；图文质量诊断见[报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/wilson_loop/hmc_production_20261120/diagnostic/README.md)。冻结的 Optimize split 为train0–59、development60–99、embargo100–139、blind140–199。IDs140–199同时预留给Pion validation、Optimize blind test与可能的Wilson比较；shared holdout尚未打开。Wilson已冻结 [D 链 RunSpec](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/wilson_loop/protocol_d_20261120.json)，只授权D0–99和D120–139且明确封存140–199。独立 `S16T16E` chain (job128528670) 是Pion anchor来源，不自动成为Optimize训练集。Pion D0–99 propagators 已由 Optimize adapter 对实际缓存集成 **100/100 验证**，但 Optimize 专属 RunSpec 和训练 receipt 尚未生成，trainable-$W$、生产 P3 2×2与 blind comparison 均为 `NOT_RUN`。

当前研究问题仍是学习型 smear 能否优于 SLSQP/强谱基；所有 production protocols、feature/parameterization、score与预算须先冻结。Pion、Optimize、Wilson共同消费 D IDs140–199时，三个分析必须在首次解盲前都锁定，后续结果在任务间相关，不能当作独立复现。输出paired-risk、KKT/residual、收敛/成本图和失败文字；任何真实 GPU测量都必须等生产工作解锁后再启动。

## 1. 当前证据和不能越界的结论

### A：可信输入与 reference 身份

`train.validate_inputs` 会检查 gauge / propagator 内容摘要、geometry、boundary、tolerance、iteration、precision 与
inversion residual。缺 metadata 降级为 `archived_diagnostic/unknown`，可信入口 residual 超界或输入不符时拒绝；
`reference_identity` 绑定实际消费的 bootstrap/reference 文件。历史 GPU environment 未知时不会拿当前机器信息回填。

### B：point / replica 同估计量和回归

- `risk_with_fixed_amplitude` 分开 training-frozen 与 validation-refit；fold artifact 保存 train/test block IDs、
  weights/scales/mass identity、search 预算与失败。
- [`cpu_close_20261119_B_regression_fitted`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_B_regression_fitted/README.md)
  是 60 datasets × 200 draws 的真实分块 synthetic regression。point−replica 偏差均与 0 相容；training-frozen
  四时间点同时覆盖 60/60，验证 refit 53/60，二项 CP 区间分别 [0.940,1] 与 [0.774,0.952]。
- 这是 toy conditional interval，训练幅度不确定度没有传播到验证区间；不可将其称为真实数据 calibration。
  `cpu_next_package_b/regression/` 仅是 5×20 smoke。测试已改为写 pytest 临时目录，防止小测试再次覆盖归档数字。

### C：公平 operator-class 表达能力测试

[`cpu_close_20261119_C_matched`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_matched/README.md) 使用全空间
色荷 covariant Laplacian $H$、Hermitian clover $B$、匹配的 point/color probes 和 train/test 独立 links；系数是同一
实数域 $[-5,5]$。$Q=H^2+\epsilon BHB$，类 B 又显式含 $BHB$，故 B oracle 在 $\epsilon>0$ 的零误差是
**构造性的可表示性**，不是模型从数据学到了 $Q[U]$，也不是物理学习优势。

三 seed mean：类 A oracle error 从 $\epsilon=0$ 的 $\sim4\times10^{-16}$ 增至 $\epsilon=0.1$ 的
 $3.27\times10^{-4}$；类 B oracle 约 $10^{-15}$。实际 SLSQP/Powell 在有限 probes / budget 下未达 oracle，
类 B Powell 约 $3.7\times10^{-3}$–$4.7\times10^{-3}$；`success=True` 不代表找到全局最优。图中误差线是三 seed
散布，远不足以作为发表级泛化区间。

![matched operator-class 误差与 seed 散布](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_matched/fig_crosslink_fair.png)

### D：BCB—response—SearchAdapter

`adapt_v2.py` 的评价器直接调用真实 BCB kernel，SearchAdapter 与 OperatorContract / MeasurementBundle 已接通；
search 与 exact response 差为 0 是同一个函数被调用两次的构造结果，不是 surrogate 精度。见
[`cpu_close_20261119_D`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_D/README.md)。

### 已有 v9 GPU 重训和一次 held-out 评估

v9 用修正后的 link-centred A1+ 特征做过 GPU 重训：3 个 $W$ seed、$\lambda_2\in\{0,0.01\}$，并报告 test IDs 70–99 的结果。这里的 $W$ 是固定随机特征基、**没有训练**；拟合的是其系数 $\theta$。因此 v9 证明 GPU feature/系数重训与一轮 held-out evaluation 已执行，不等于用户关心的 trainable-$W$ 学习型 smear。test 风险相对 Gaussian base 为 2.12×；候选与 7 参数 SLSQP 的 $R_{SLSQP}/R_{learned}=0.998$，95% CI [0.78,1.18]，只是“未检出差异”，不是等效证明。reference gate 未通过，official candidate score 仍为 null。

v9 的 test IDs 已经评估并公开，不再是可以重复使用的 blind set。manifest 保存 protocol、feature、$W/\theta$、IDs、propagator cache 和 dependency hashes；引用的 provenance 还列出 PyQUDA/MPI 软件版本，但当前材料没有完整训练命令/设备型号与 driver receipt。Kunshan live byte audit 已把其 gauge 输入身份从“本地缺 raw 文件、尚不能验证”更新为“远端 90/90 raw-file hashes 匹配”；原始 propagator bytes 仍未恢复。后续应补齐可追溯的生产 receipt，并在新独立链或严格冻结且未参与调参的 held-out block 上评估，不要重跑或重命名 v9 test。历史 `unified_v1/` 在包 B 开发中曾被同名输出覆盖；
该 fold 目录未纳入 git，仓库内没有可恢复的旧文件。旧点值留档但旧 fold 内容不再有原身份，事故记录见
[`cpu_next_package_b/README.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_next_package_b/README.md)。此结论限于当前仓库，不代表检查过外部备份。

补充归档核验：`results/kunshan_logs/pipe_127946355.log` / `pipe_127946906.log` 是较早的 `s16t16-pilot-v1` signed-mixture GPU 测量记录，不是 trainable-$W$ 训练。90/90 配置行与 pion `s16t16_v1` development/validation provenance 完全相同；v9 manifest 明确复用同一 validation provenance，test IDs 仍为70–99。因此这些日志确认了历史测量 receipt，但不能补成新 blind comparison，也不能把已观察的30个 test IDs再用作独立检验。逐配置哈希、残差/耗时图和 crosswalk 见[Kunshan archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/archive_audit_v1/README.md)。

**GEVP200 不能补成独立 blind ensemble（2026-11-20，live byte audit 已解开 hash 差异）**：旧 crosswalk 中 GEVP200 的 180 条记录与 snapshot hash 字段相同、与主 manifest 同 ID hash 字段不同；新审计发现两套字段各自都与远端 raw-file bytes 对上（GEVP200/C 为 180/180，旧 pilot/S16T16 为 90/90），而 S16T16、B、C 的重叠 gauge payload bytes 逐 ID 完全相同。全量矩阵与图见 [live archive audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/README.md) 和[身份图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/kunshan_logs/live_archive_audit_v1/identity_and_duplicate_payloads.png)。因此这些 hash 差异来自 NERSC header，不是不同 gauge-link payload；GEVP200 validation 已公开分析且 reference gate 失败，不能用作新的独立物理验证或 fresh blind test。记录中的旧 `measure.py` 源码字节已从 Git 历史恢复；下一步不再索取已在 Kunshan 归档中的 gauge files，而是补 v9 propagator / run receipt，并冻结新独立链或未触碰的 blind block，完成 P3 2×2 和 trainable-$W$/initializer 对 Gaussian、同预算 SLSQP、强谱基的配对实验。

## 2. 下一步高优先级：trainable-$W$ 学习型 smear vs SLSQP / 强基线（需新的生产数据）

### 研究问题

是否存在一个从 gauge-local 特征训练出来的 smear / optimizer，在**新的独立 held-out gauge configurations** 上同时改善
物理 loss、收敛成功率或总成本？目前答案未知。学习可能帮助表达能力、参数初始化或预算有限时的优化；同一 feature family、
同一参数域下的精确 global optimum 不会因为用了 neural network 而更低，但有限样本泛化、局部最优和计算成本可能不同。

### 预注册对照

1. 固定 geometry、action、source/sink、精度、收敛残差和 stopping rule；train/dev/test gauge IDs 事先隔离，test 不回看。
2. 固定确认性比较族F=2：C1=trainable-W vs同预算SLSQP（预固定参数化/多起点）；C2=trainable-W vs一个固定强谱基（建议degree4 Chebyshev，精确contract待审）。所有臂同一frozen objective/reference、paired IDs与双预算口径。Gaussian diffusion和fixed-W为secondary/mechanism；若扩充确认性主张，先扩大family并冻结错误控制。
3. 若声称“学习型 optimizer”优势，明确区分：学习 kernel weights、训练 gauge→kernel 的网络、学习初始化、或学习搜索策略；
   不能用固定随机 $W$ 的 $C_{fit}$ 回归代替真实网络训练。
4. 同一 gauge configurations、probe/source、validation target 和资源预算做配对；匹配数值精度、残差和成功判据。
   分列 setup/training、inference、solve、总 walltime、GPU memory、失败率与有效样本数。
5. 预声明主效应量、最小有意义改善、block/bootstrap 层级与 sample-size/power；F=2建议Bonferroni各one-sided (1−α/2)下界（family-wise至少1−α），α及r_star/样本量仍待定；描述性未校正CI不能替代同时确认性界。paired CI 按独立 configurations，而非
   把 optimizer draws 当独立数据。
6. 消融 real / shuffled / symmetry-preserving shuffled features、W seed、hidden width、regularization、basis order；
   排名若被谱基或 Chebyshev baseline 解释掉，应如实作为反证。

现有 P3 的 class×optimizer 2×2 预注册见 [`doc/optimize_p3_design.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/doc/optimize_p3_design.md)：七幂类 / 嵌套 $Q$ 类 × SLSQP / Powell。它检验算符类收益能否与求解器效应区分，**本身不等价于 learned $W$ vs SLSQP 的盲测**；真实学习型 smear 对照仍需单独保留 Gaussian、同预算多起点 SLSQP、学习得到的 $W$ 和强 Chebyshev/spectral 基线。

### 可证伪的学习实现路线

| 路线 | 可能带来的收益 | 必须对照的诊断 |
| --- | --- | --- |
| gauge-local invariant features → coefficient initializer → bounded projection → SLSQP polish | 复用相似 ensemble 配置，减少收敛所需目标调用 | 与零初值/随机多起点 SLSQP 同总 objective-call 和 walltime；画每配置残差轨迹与累计训练摊销成本 |
| learned restart / trust-region proposal selector | 固定总预算下更快找到低 risk 区域 | 由 evaluator 限制 proposal 次数；比较 best-so-far risk、成功率、失败 seed 和预算曲线 |
| symmetry-preserving learned operator basis / W | 扩大或重排 smear 函数族，可能改善跨配置迁移 | 与 Gaussian、同阶 Chebyshev/spectral、强手工协变基线配对；做 shuffled-feature 与 basis-order 消融 |

实现边界已在[冻结方案草稿 §1.1](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_freeze_draft.md)按当前源码具体化：v9 的 $W$ 按 seed 随机生成后固定，Powell 只优化 $(c,v)$；它不能充当 trainable-$W$ 结果。新的[`trainable_w.py`](trainable_w.py)与[CPU原型报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/trainable_w_cpu_prototype_20261121/README.md)已用实际 feature/kernel 接口验证共享实参数 $W,c,v$ 的梯度、更新、link-anchor signed-permutation 协变和 Hermiticity，但目标仅为同模型族的 synthetic coefficient fit。生产 `train.py` 仍未集成这条训练路径；下一步须在协议决策冻结后把特征/参数更新接入真实测量与候选评分，再和fixed-$W$机制对照、Gaussian、同预算 SLSQP及指定 Chebyshev/spectral 强基线比较。CPU原型的对称性/梯度检查只验证实现，不证明正定、真实 held-out gauge 泛化或物理优势；reference gate失败时不得报物理分数。

同一有限维凸二次目标和相同约束下，oracle 的全局训练最优值是下界；学习方法更可信的优势主张是有限预算收敛更快、跨
配置 amortized 总成本更低，或在明确扩大的函数族上改善 held-out 物理目标。所有路线都要交 paired test-risk / residual 图、
成本表和失败案例文字；不得把训练集更低目标或同一目标的 surrogate 误差为零当作学习优势。

### 交付与诊断

- 新目录 `results/optimize_gaussian/gpu_2x2_<id>/`，保存 protocol、seed、输入/代码/设备 hash、raw traces、训练状态、
  残差和失败样本；新 blind test 使用一次后即标记已观察。
- 图：每个独立 seed 的 paired test-risk 差及区间、收敛残差/迭代轨迹、总成本分解；另附 baseline × optimizer
  表格和失败文字说明。
- 开跑前的拒绝 / 回归检查：验证实际 $W$ 和 gauge/propagator provenance、geometry / boundary / precision / residual 与 source/sink 约定；断言 train/dev/test IDs 两两不交、blind test 不参与拟合或选参；逐臂校验输入 links、objective、参数域、收敛标准和固定预算一致。失败、NaN、预算截断与 solver flag 必须分开保存，不能只用 `success=True` 判收敛。
- 主图应同时给每配置 paired risk 差及 CI、best-so-far risk 对 objective calls 曲线、walltime 和训练摊销分解、残差 / KKT 与失败率；objective-call 预算与 walltime 预算分别比较，不把其中之一代替另一个。配一段文字解释样本排除、失败、弃权和边界。
- 只有真实 GPU RunSpec / receipts 与同预算 held-out 结果齐全后，才可讨论 learned smear 优势。

当前工作环境未安装 CuPy、mpi4py、PyQUDA / pyquda_utils、torch，且没有 `nvidia-smi`；本项没有真实 GPU 证据，标 `NOT_RUN`。

### v9 归档 provenance 复核（2026-11-20）

[v9 provenance audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/v9_provenance_audit_v1/README.md)已从本地 Git 历史补齐可恢复的源码身份：manifest 声明的四个训练依赖有 4/4 个 hash 可在当前源码或 Git 历史中精确找回；features/kernels/submission 与当前文件相同，旧 train.py 的精确字节来自 commit `ea83f9e`；statistics.py 的 `statistics_sha256` 与当前文件相同。此后不再重复搜索这些源码 hash。

本轮对 `train.py` 加入输出保护后，v1 的冻结 audit `verify` 因源文件 hash 改变而正确拒绝把当前工作树冒充冻结输入；v1 历史产物保持原样。新的 [v2 audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/v9_provenance_audit_v2/README.md) 在独立目录记录当前 source hash 并通过 `verify`：manifest 的4个依赖仍有4/4个能从当前源码或 Git 历史恢复，原 test IDs 仍与已观察的 Pion validation 重合30/30。

尚未解决的是真正的运行与输入来源：v9 manifest 没有 training environment、硬件、driver、package-lock 或命令 receipt；其 gauge IDs 70–99 的 raw-file hashes 已在 live archive audit 中与远端 S16T16 文件90/90匹配，但原始 propagator bytes 仍未恢复，原 manifest 也没有绑定其十个输出文件的 hash。fit/dev-val/test 划分互不重叠，但 test IDs 70–99 与已使用的 pion validation 30/30重合，不能称为 fresh blind test。v9 仍是固定随机 `W` 下拟合系数，不是 trainable-W 结果。下一步补齐运行 receipt 与 propagator 输入 provenance；若不可恢复，明确保留缺项，并按新协议采集独立数据，不要把当前 source hash closure 说成完整复现。

## 3. 后续 CPU 方法学工作

### 已完成：condition number / rank / KKT / multi-start / 固定预算曲线

[CPU 收敛诊断目录](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_convergence/README.md)包含逐 seed、逐起点和逐
budget 原始记录、condition/rank 图、objective/KKT/test-error 预算曲线和文字说明。A 类设计为 8/8 满秩，B 类 10/10
满秩；列缩放后条件数 $5.52\times10^5$–$6.45\times10^5$，属于满秩但明显病态。每个 seed/class/epsilon 使用相同的
5 个起点，目标函数调用上限从每起点 12 到 400，并按 seed 汇总标准误。

在当前有限合成设计中，SLSQP 的 5 个起点均于最大预算内成功终止，KKT 残差约 $10^{-9}$，实际总调用约 380–510；
Powell 的 120 个最大预算起点都耗尽 400 次/起点，残差约 $10^{-2}$。预算耗尽单独记为截断，不算优化器内部失败。
此结果支持“当前 C 合成目标上 SLSQP 是更强的数值基线”，不证明 SLSQP 对真实物理 smear 总体最优。

### 可选的 CPU / 统计扩展（不阻塞真实 W 主问题）

- B 的 stress 已扩展到三个质量，但固定一种相对噪声结构；C 原有 20 个新 independent links/probes datasets 的最坏 Bernoulli MC SE 约 0.112。现已另做 N=100 独立 follow-up（seed 1100–1199），目标为最坏 Bernoulli MC SE 0.05；这仍不是 CP95 半宽 0.05 或发表级物理校准。后续 CPU 新噪声结构或更大 N 必须先预声明精度/功效，另开结果目录，给 dataset-level 区间、误差条、失败样本文字和图；不能把 synthetic 结果当作物理泛化或真实 $W$ 训练。

### 已完成：B 时间相关噪声 / 错误 reference / block length / train-amplitude propagation

[Package B stress 结果](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_B_stress_v2/README.md)用 200 个独立 dataset/cell，
扫描 configuration AR(1) $\rho=0,0.5,0.8$、time AR(1) $\rho_t=0.5$、block length 2/5/10 和 reference mass 偏移 0/0.02/0.05；
训练与 validation 按原配置顺序切分，中间留两个 block embargo。每份 JSON 都有 dataset-level CP 区间和 q-profile/shape 检查图。
训练 amplitude 与 mass bootstrap draws 配对传播；错误 reference 下 true q profile 的 interval coverage 可仍高，但 q=1 shape
interval 全窗通过率变为 0/200，说明 coverage 与 reference 有效性需要不同判据。初版 v1 因随机交错相关 blocks 不合格，已在
自身 README 标为 superseded；保留产物供审计，不引用其点值。

- B stress 仍是单通道、固定相对噪声与质量已知的 synthetic 方法检验；若继续扩充噪声/相关结构，需先预注册 MC 精度，不覆盖 60×200 基线。此类扩展可在 CPU 完成，不需要 GPU；真实 $W$ 与 blind test 则仍需 GPU / 生产输入。

独立的 time-AR scan 现有 [400 datasets/cell 图文诊断](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_B_timear_v1/README.md)：固定真实质量 $m=0.5$ 和 configuration $\rho=0.5$，扫描 time $\rho=0,0.5,0.8$ 与 reference offset $0,0.03$。正确 reference 的四时点同时覆盖率仅 0.6125–0.655（逐 cell CP95 已列），错误 reference 全部为 0/400；没有 gate，因此不得解释为 reference 认证或弃权率。此结果凸显相关 blocks 下当前 percentile intervals 欠覆盖，仍仅适用于声明的 synthetic amplitude fit。

### 已完成：C independent links/probes 扩样

[预注册、20 个新增数据集原始记录、两张诊断图与逐预算表](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_expanded_v1/README.md)：seed 100–119、$\epsilon=0,0.1$、每起点目标调用预算 25/100/400、3 个共同起点；80/80 class×epsilon×dataset 设计满列秩，缩放条件数 $5.42\times10^5$–$7.31\times10^5$。在 $\epsilon=0.1$、最大预算下，A/SLSQP test error $4.16\times10^{-4}$、B/SLSQP $3.57\times10^{-5}$；Powell 对应 $8.14\times10^{-2}$ / $1.10\times10^{-1}$，60/60 起点预算截断。20 datasets 的 paired intervals 是有限描述；目标预算匹配不等于 walltime 匹配，因为 SLSQP 解析梯度不计为 objective call。仍不回答 learned smear 对 SLSQP 的物理比较。

### 已完成：N=100 独立 C CPU follow-up

[新 seed 预注册、200 个 class×epsilon cells 原始 trace、配对区间和两张图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_followup_n100_v2/README.md)使用 seed 1100–1199、$\epsilon=0,0.1$、3 个共同起点、25/100/400 objective calls/start。200/200 cells 成功；最大预算下没有 solver-before-budget failure 或 large-residual success，5165 个 budget exhaustion 均按截断保留。$\epsilon=0.1$ 时 Powell−SLSQP held-out error 在六个 class×budget 条件都为正且 dataset bootstrap CI95 不跨零；例如 A 类 400 calls/start 为 0.07974 [0.07855,0.08103]，B 类为 0.11097 [0.10991,0.11183]。该独立重复加强的是此 synthetic matched-link 目标上的 SLSQP/Powell 数值基线，不是 learned smear 优势，也不代替真实 GPU $W$。

第一次 N=100 follow-up 的 100 个 seed loops 在内存中完成，但写盘时错读 `protocol.json` 而未持久化任何 raw/summary；审计记录见 [v1 RUN_REVIEW](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_C_followup_n100_v1/RUN_REVIEW.md)。修正后用新 seed 与独立 v2 目录完成，不复用失败 run 的结果。

### 已完成：B 多质量 reference-shape sensitivity

[三质量 preregistration、原始记录与两张图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_close_20261119_B_multimass_v1/README.md)按质量 $m=0.25,0.5,0.9$、reference mass offset $0,0.03$，每 cell 400 独立 datasets / 400 paired bootstrap draws 做配对对照。正确 reference 下四时点同时覆盖 $q=1$ 的比例为 0.730–0.770；错误 reference 下均为 0/400（CP95 上界 0.00918）。pointwise 覆盖仅 0.8975–0.9275，显示当前 percentile interval 本身欠覆盖；同时 q-profile 覆盖与 $q=1$ reference-shape 检查必须分开解释。此结论只适用于固定 mass、late-window unweighted amplitude 的 synthetic 设定，不等于生产 covariance fit 或 learned smear 优势。

### 已完成：有限预算 learned-initializer 可行性 toy（不等于 learned smear）

[预注册、逐实例结果与两张图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_initializer_toy_v1/README.md)在 8 维异质 SPD 二次目标上用 200 个训练实例、100 个 IID held-out 和 100 个分布偏移实例，比较 learned initializer + SLSQP、zero/random 多起点 SLSQP、Powell 与一个固定 schedule 的 Chebyshev 迭代；预算为 8/24/64 objective calls。IID 下 budget=8 时 comparator-minus-learned risk：zero/random SLSQP 为 0.763（paired CI95 [0.634,0.903]），Chebyshev 为 0.113 [0.077,0.154]；budget=64 时 shifted 组 SLSQP 与 learned 差约 $-7.3\times10^{-12}$，已到数值收敛尺度，不能称实质优势。训练约 0.00291 CPU 秒，成本按 100 次部署摊销，并单列推理/求解耗时。解析标签让该 toy 对学习器有利；当前 Chebyshev 实现非最优；多比较区间未校正。因此只说明某些异质目标的**有限预算初始化**有算法可行性，不能推出 learned smear、真实 gauge 数据或物理风险优越。

已进一步在[项目内 $H/B$ cross-link objective](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_operator_initializer_v1/README.md)上做预注册测试：40 train / 10 validation / 40 IID held-out / 40 shift links，用 gauge-invariant traces/Frobenius summaries 学预测训练 links 上实际 SLSQP 得到的系数。预算 25 时，IID zero/random SLSQP minus learned error 为 0.04907（dataset CI95 [0.04508,0.05315]），shift 为 0.04868 [0.04431,0.05329]；但 IID strong spectral minus learned 为 $-1.90\times10^{-4}$ [$-2.16,-1.63]\times10^{-4}$，即该谱基线略优；shift 下差值为 $+4.08\times10^{-4}$ [$3.55,4.64]\times10^{-4}$，有限条件下 learned 略优。训练/选参约 1.339 CPU 秒；预算 400 时 SLSQP 误差已更低。谱基线不是最优约束 Chebyshev，shift 仅扩大 $\epsilon$。结论只限这一合成 operator objective：initializer 有时可改善低预算 SLSQP，但没有一致超过强谱基线或高预算 SLSQP；没有真实 $W$、learned smear kernel 或物理优势证据。

### 已完成：冻结 initializer 结果的训练成本摊销后处理

[独立成本图文与表](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_initializer_amortization_v1/README.md)只后处理已有 `cpu_operator_initializer_v1/raw.json`，没有重跑或改写 synthetic 数据。一次训练/选择成本为1.339 CPU秒；按每个已观测 cell 40条 test links 的部署 wall time 均值，initializer 相对 zero/random SLSQP 的摊销 break-even 为192–5,203次重复部署。相对该实现中的 fixed spectral baseline，六个 cell 的 spectral 单例耗时都更低，因此 CPU 时间上没有 break-even。配对 risk 仍取决于 population：IID 下 spectral 略优于 initializer，epsilon-shift 下 initializer 略优；高预算时 SLSQP 的 held-out risk 更低。该结果说明有限预算 warm-start 有条件可行，但训练开销与谱基成本使它没有稳定的总成本优势。计时只来自一个 CPU toy、每 cell 40条已观察样本；epsilon-shift 不是一般 gauge 分布迁移，谱基也不是最优 Chebyshev。图和 CSV 均不构成 learned smear 或物理优势证据；不应重复同一 benchmark。

## 4. LatticeArena 可扩展部分

- **物理任务层**：新的 smear family、observable、momentum / irrep、边界条件通过 `OperatorContract` 和 frozen protocol 声明。
- **测量层**：`MeasurementBundle` 提供新响应矩阵/field capability；真实采集走 measurement plan、RunSpec 和 preflight。
- **求解层**：`SearchAdapter` 接 Powell/SLSQP/learned optimizer，外部预算、统一 stop rule、收敛 trace 不依赖模型自报。
- **统计层**：共享 independent/paired block resampling、reference gate、置信区间与 multiplicity spec；物理认证由 receipt 链驱动。
- **研究层**：扩展 basis、对称性保持的 feature ablation、multi-momentum / multi-volume test；每个方向都保留 blind split、
  strong baseline、成本与失败诊断。

## 5. 下一个 agent 开工顺序

D01 的C1/C2确认性族已经确定（F=2）。本节第一步沿 **D01 → D04 → D06** 选择reference与最小效应，并落实D11固定degree4 Chebyshev建议的物理contract，记录研究者所选方案及理由，再按D02–D19其余项目回填统计、数值和执行约束；未批准项继续保留TBD。所有后续诊断仍须给出输入、planned/有效分母、失败/弃权状态、图或清楚文字流程及证据边界，不能用方案文本冒充新实验。

先审阅新的 [Optimize 生产前研究决策单](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_decision_review_20261121.md)：其中D01–D19逐项区分现有证据已支持的约束与研究者仍须选择的TBD，提供建议/备选、估计量与成本后果、分母/失败状态和建议图表。所有建议仍是 `REVIEW_DRAFT_NOT_FROZEN`；r_star、reference、solver残差/预算、弃权与统计规则不得从旧pilot/toy回填。特别先明确fit/dev-only开发与sealed最终blind的RunSpec阶段表示，避免builder为全部test输入绑定hash时提前读取sealed bytes；当前fixed-W训练入口也不能仅因worker/preflight通过就宣称trainable-W。该决策单本轮只做文本/静态接口审阅，未运行测试、生产输入读取或训练。

1. 当前 CPU 通用 SPD 与项目 $H/B$ cross-link initializer 只显示短预算下对部分 zero/random SLSQP 的条件性改善；IID strong spectral 略优，高预算 SLSQP 更低。因此**尚无稳定超过强基线的证据**，不再以相同 synthetic labels 扩样。v9 GPU feature/系数重训、固定随机 $W$ 与 IDs70–99 的 held-out评估已经做过；不要把固定$W$说成训练所得$W$。先读[v9 provenance audit](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/v9_provenance_audit_v1/README.md)：可恢复的源码 hash 已闭合；仍缺v9运行/设备receipt与原始propagator bytes。D链0–99的Pion propagator与receipt现已核验且可复用，Optimize下一步先冻结 Optimize-specific RunSpec、objective/reference/预算和代码hash；因Pion reference gate失败，未经独立确认的新reference只能支持明确标注的开发诊断，不能产生物理分数。任何模型/solver盲测须在共享holdout锁定后另行解盲。
2. **冻结 P3 决策量与真实 RunSpec，再运行 GPU 实验。** [`doc/optimize_p3_design.md`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/doc/optimize_p3_design.md) 已将实用改善阈值和样本量/功效标为 `TBD/NOT_RUN`。RunSpec 生成的 worker 命令指向 `train.main`；外层 `worker_runspec` 通过 `hard_timeout` 监督完整训练子进程，并在成功终止后核验产物 hash。CPU 侧现已把 `solver_contract` 接入 `train.optimize`：显式协议必须冻结调用数、walltime、KKT residual 定义/阈值及 solver-success 要求；RunSpec builder 在绑定输入前拒绝缺失策略，child 核验 protocol hash；最终点重算与 KKT probes 同样计入预算；拒绝时写 no-clobber `diagnostic_only` 收据并在 learned-candidate dev-val/test 评分前停止。确定性调用轨迹和文字说明见[CPU 接线报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/solver_contract_train_integration_cpu_v1/README.md)；相关四模块 **87 passed**。它只验证 CPU fixture，不代表已选好生产策略、GPU/QUDA 中断安全或物理 PASS。

   下一位 agent 的顺序：先请研究者冻结最小有意义效应、KKT residual 是否适用及其阈值、objective-call 口径、walltime 计时边界、失败/abstain、paired CI 层级、多重性、样本量与停止规则；不得从 CPU 玩具值回填。然后绑定真实每臂 configuration IDs、同一 links/probes/target 与双预算，生成 production RunSpec 并通过 hash preflight。reference FAIL 时所有风险仍标 `diagnostic_only`。获得 GPU 与数据 split 授权后，依序做短时启动/中断 smoke、七幂/嵌套$Q$ × SLSQP/Powell 2×2和real/uniform/shuffled消融；该2×2只分辨算符类与solver效应，不回答 trainable-$W$ 是否优于 SLSQP。每个诊断必须交付 paired CI、有效秩、calls/time best-so-far、成本拆分、KKT/residual、失败/弃权图或清楚文字解释。
3. 主候选固定为真正trainable-$W$，两个确认性contrast固定为同预算多起点SLSQP与固定强谱基（建议degree4 Chebyshev）；Gaussian/fixed-W为secondary/mechanism，initializer/restart单独定义不冒充learned smear。固定阶数来自偏谱类heat-kernel合成诊断，不能称物理最强或从blind调阶。匹配objective-call和walltime两种预算，分列setup/training、inference、solve、总成本、GPU memory、KKT/residual和失败率；输出paired-risk差/区间图、best-so-far收敛图、成本分解图和失败样本说明。每项实际对照同时报告planned/valid/failure/abstain分母和文字边界；软件预检交数据流/receipt与文字说明。CPU toy结果只支持有限预算算法可行性，不能替代真实smear结论。
4. D IDs140–199是Pion/Optimize/Wilson共同持有的60个未读配置；Wilson 已有封存该区间的 RunSpec，但 Pion/Optimize 的全部物理 candidates 与 score/endpoint 仍须在任何读取前共同冻结源码与分析 hash。一次 shared holdout 解盲后不可再用于调参或作为多份相互独立的验证。保存所有失败和预算截断；无GPU/生产输入或该holdout已被打开时，把相应实验标为`NOT_RUN`/已观察并说明边界，不得伪称blind。
5. 即使得到负结果，也保留结果图、区间、失败/弃权表和解释并关闭对应研究分支。production 2×2、真实trainable-$W$/initializer与新blind comparison完成前，本文件不得删除。

### 已完成：nested solver contract 的 CPU 固定样例与 Optimize 接线诊断

[`solver_contract.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/solver_contract.py) 与[`诊断报告`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_solver_contract_v1/README.md)实现并检查 objective-call cap、协作式 walltime、非有限目标、solver success、显式 residual 阈值、最终参数独立重评估、逐臂有序 configuration ID 一致性，以及只把 accepted receipt 交给 `core.search`。原始独立 adapter 快照是 **11 passed**；加入 residual-probe 计数与 budget-exhaustion 传播用例后，`test_optimize_solver_contract.py` 当前为 **13 passed**。原报告中的六个确定性软件场景为1个accepted、5个拒绝；新增两个用例专门验证 KKT probes 不改善 best-so-far 以及 KKT probe 自身耗尽预算时 fail closed。这些是覆盖场景数，不是估计出的失败率。paired ID 检查只核对 ID/order/hash，没有实际 paired-risk 比较。

原独立 adapter 报告含 calls/time best-so-far 曲线、接受/拒绝计数图、原始逐例 receipt、CSV 失败表和边界说明。随后已将其接入 `train.optimize`、显式 hash-bound `train.main` 与 RunSpec preflight，并扩展定向 CPU 测试：接受样例为 1 次 solver 调用 + 1 次最终点重算 + 5 次二维 KKT 探测（共7次）；KKT 探测计入 calls/time 但不进入 optimizer best-so-far。预算仅容纳前两次调用时，第3次 KKT 请求触发拒绝，训练入口生成 no-clobber rejection receipt、`physical_score=null`，不写 `results.json` / `manifest.json`，也不对 learned candidate 继续 dev-val/test 评分。RunSpec 测试验证没有完整策略时在输入 hash 绑定之前拒绝。完整的固定样例、测试路径和范围限制见[训练接线 CPU 报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/solver_contract_train_integration_cpu_v1/README.md)；`test_optimize_solver_contract.py`、`test_optimize_runspec_builder.py`、`test_optimize_training_protocol.py`、`test_optimize_gaussian.py` 合计 **87 passed**。

walltime 仍是同步的 cooperative guard，无法中断正在执行的 objective/native/GPU call；慢调用可超时一次后拒绝，不能称 hard stop。CPU gate 接线已完成，但 production RunSpec、策略阈值、reference/统计决策、paired risk 与真实 GPU/QUDA receipt 均未完成，故保留本 TODO。下一步先冻结研究策略及真实文件输入/输出和 hash，再生成 production RunSpec；授权后先完成 GPU 短时启动/中断与设备回收诊断，最后才能运行2×2和learned-smear比较。报告需同时提供图或可复查文字流程、paired 区间、calls/time best-so-far、成本、KKT/residual与失败/弃权解释。

**Walltime 语义与建议（阈值仍待研究者冻结）：**当前 `run_solver_with_contract` 的 walltime 是协作式软上限：objective 调用开始前检查，返回后若超限便拒绝该次候选并停止后续调用，但无法中断正在运行的 Python/native/GPU 求解；实际用时可超过上限一个调用时长。由于主对照要求匹配 walltime 和 objective-call 两种预算，我建议正式比较采用可终止的 hard walltime cap；保留当前 wrapper 作为 CPU/诊断 soft-cap 路径，并明确报告超限时长，不能把它称为严格匹配的生产预算。研究者仍须在 RunSpec 中冻结 cap 数值、startup/training/inference/solve/teardown 是否计入总时长和超限状态口径。

**Hard-cap 的可行实现：**由 parent 进程持有 deadline 和冻结 RunSpec，启动独立、可杀除的 worker/process group；worker 在子进程内初始化求解器/GPU，从只读输入路径执行一个完整 arm 或预先冻结的配置批次。每个 objective 完成后，worker 原子写入包含 source/input/arm identity、calls、累计时间、best-so-far 和最后成功候选的 checkpoint/receipt。deadline 到达时 parent 发送 TERM，宽限期后 KILL，并原子写 `hard_timeout` receipt，绑定退出码、elapsed、最后 checkpoint hash、完成调用数及被中断的 in-flight 调用；该调用不得被记为成功或纳入 risk。禁止 fork 已初始化的 CUDA/QUDA context；GPU setup、模型训练、worker启动和收尾按冻结规则计入各臂成本。

**Standalone CPU hard-timeout smoke 已完成，production 接线未完成（2026-11-20）：**[`hard_timeout.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/hard_timeout.py) 现能为无 shell 的独立 worker 进程组实施 deadline、TERM/grace/SIGKILL、checkpoint/log 收据和 no-clobber 发布；清理未确认时返回 `termination_failed`，不对仍可能变化的 checkpoint/log 生成 hash。文本时间线和原始汇总见[hard-timeout CPU diagnostic v2](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/hard_timeout_cpu_v2/README.md)及其`summary.json`。四个合成场景分别为正常退出（4次durable calls/0.253s）、TERM响应型超时（2次/ cap 0.220s、总0.239s）、忽略TERM后SIGKILL（4次/总0.314s）和worker exit 7；所有输出的`physical_score=null`。额外的定向用例注入SIGKILL拒绝且保留一个TERM-resistant descendant，监督器在有界时间内标`termination_failed`、不哈希可变文件，并由延迟marker证明子进程仍存活；该失败被正确保留，而非记作hard-timeout成功。聚焦测试 **9 passed**，覆盖正常/超时/异常/启动失败/进程组子进程/TERM-resistant worker/KILL拒绝/no-clobber/输入冲突。早期v1报告保留了初版SIGKILL `PermissionError` 的诊断截面，v2已按失败闭锁逻辑重跑。

这只证明 standalone CPU 进程监督器在这些合成条件下的执行控制；不证明SciPy/native/GPU/QUDA训练可以被正确中断，也未计生产初始化、训练或启动摊销。原下一步“先接入 frozen RunSpec”现已推进到**执行层 CPU 闭环**：[`worker_runspec.py`](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/worker_runspec.py) 在 worker 启动前解析无重复键的 RunSpec、校验协议/源码/输入文件 SHA-256、检查 split ID 不重叠及 no-clobber 输出，再把 RunSpec hash、文件身份、split 和 hard-timeout 结果写入执行收据。schema v2 还要求显式 child environment，避免继承未绑定的 parent environment；receipt 仅存环境 hash 和变量名。新增可选 `outputs.artifacts` 使 parent receipt 在子进程成功后记录训练产物 SHA-256；可声明位于 child 新建目录的产物路径，失败/超时/成功 leader 留下进程组子进程时不接受其产物，缺件和CLI非零退出也会显式标记。v3 的环境隔离与 preflight 图文仍见[worker RunSpec CPU 报告](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/worker_runspec_cpu_v3/README.md)，新 receipt 行为的合成文字诊断与 **24 passed** 见[worker RunSpec CPU v4](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/worker_runspec_cpu_v4/README.md)。v1、v2报告保留为历史快照，不覆盖。

流程级 launcher 已连接到 builder 生成的 `train.main` 命令，原 CPU builder→supervisor pytest fixture 仍用假 child 检验 parent artifact receipts；新增[synthetic CPU integration](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/cpu_train_main_supervisor_v2/README.md)则在独立 worker 子进程中真正调用 `train.main`，保留 SciPy Powell 与 solver contract，并验证4项训练产物 hash。solver 拒绝 JSON 仍列入 RunSpec optional diagnostics，父级只在子进程组稳定后记录其 hash；该字段与成功 artifacts 分开，非零 child 仍保持失败状态。实际 Optimize production RunSpec/策略阈值尚未冻结，也未验证 GPU/QUDA context、设备回收、真实 basis cache 和 solver-arm checkpoint。下一位先冻结 Optimize-specific protocol、允许输入/输出、reference/statistical endpoint 与策略，再让 builder 生成真实文件 hash 绑定的 RunSpec；确认 `results.json` / `manifest.json` 等列入 `outputs.artifacts` 并由 parent receipt 核对成功产物 hash，同时审阅 `outputs.diagnostics` 中的 rejection receipt hash。CPU相关 6 模块合计 113 passed；新 integration 是单独的直接执行诊断，不是额外 pytest 通过数。之后仅在获授权 GPU 环境做短时启动/中断 smoke，记录设备回收、显存、setup/training/inference/solve/teardown walltime。不得把 synthetic fixture 当 production GPU hard-cap 或物理比较。若研究者选择软预算，保留 cooperative solver wrapper，但报告每个超限调用的 overshoot，不宣称 hard cap。真实比较仍需交付 paired-risk 区间、calls/time best-so-far、成本图、残差/失败/弃权表与解释；不得把 CPU fixture 当统计结果，也不得扩样相同 synthetic labels。

硬件范围说明：真实 $W$、P3 的生产数据 2×2、metadata 复采与 blind test 依赖 GPU/生产输入；§3 中新增噪声结构或 independent links/probes 的统计诊断仍可在 CPU 做。若选择这些 CPU 支线，必须独立预注册并配 paired 区间图、失败样本和文字解释；它们不能替代真实 learned-smear 对照。

### 2026-11-21 补充：实际 hopping correlator 的 trainable-W 链式梯度（CPU）

此前解析梯度只验证 synthetic coefficient-MSE。现在[`trainable_w.correlator_and_gradient`](trainable_w.py)将链式梯度接到真实 `features.directional_features` 与 `kernels.apply_kernel` 的 paired forward/backward hopping correlator，并明确包含每个方向独立空间中心化的伴随投影。新增[有限差分收敛报告与图](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/results/optimize_gaussian/trainable_w_operator_gradient_20261121_v1/README.md)：H=2合成fixture的9个步长×7个W/v/c参数共63项，63 valid、0 failed、0 abstained；固定测试步长2e-6的最大绝对误差约`3.52e-8`，步长扫描最佳约`3.24e-9`（步长`1e-4`）。输入是确定性合成SU(3) links与复probe field，空间存储(z,y,x)、方向(x,y,z)；没有使用生产gauge/propagator、GPU/QUDA、reference或sealed IDs。

该梯度报告本身完成的是“参数→实际CPU hopping correlator”局部算子导数核验，**没有**验证ensemble risk/reference的导数、训练选择、SLSQP对照或生产`train.main`。另一个独立D11 CPU候选现已覆盖Gaussian sandwich/positivity代数，但仍未接入生产训练。后续只有D04/D06及其他研究合同获审阅后，才把parameterized measurement evaluator接入RunSpec-bound `train.main`，用独立CPU fixture核验数据流/hash/failure receipt，再另行申请GPU验证。不得把63个有限差分点当作样本或物理证据。

### 2026-11-21 补充：确认性基线与下一步决策交接

Optimize 主比较必须同时保留同预算 SLSQP 与一个预先固定的强谱基线：用户已将确认性族定为 `F=2`，分别比较 trainable-W 对 SLSQP、trainable-W 对强谱基。现有[生产前研究决策单](https://github.com/DianjunZhao/LatticeArena/blob/54f0e97ba85b7f8f724c31d9f9d3512f040583a9/tasks/optimize_gaussian/protocol_decision_review_20261121.md)已含一页文字流程和 D04/D06/D11 备选审阅表；其中 degree-4 Chebyshev 只是待批准的固定基候选，operator、谱尺度、系数域/正则、共享 objective 和 calls+walltime 双预算仍须解盲前冻结。CPU heat-kernel 结果不能证明该谱基对物理问题最强。

当前最先决的是 D04 reference 与 D06 最小有意义物理效应：Pion reference 仍 FAIL 时，任何新风险都只能标 `diagnostic_only`，不得填造 `r_star` 或解封盲测。研究者决策与策略冻结后，执行者才生成真实文件/source/environment hash 绑定的 RunSpec，接入真正更新 W 的训练入口，交 CPU 接口/梯度图文；另行授权后再做设备 smoke 与真实比较。交付须含两项 paired-risk 区间图、calls/time best-so-far、成本拆分、residual/KKT、planned/valid/failure/abstain 分母及失败解释。本轮没有训练、GPU 或 sealed split 数据读取；TODO继续保留。

### 2026-11-25：bounded block-risk 的非渐近校准候选与依赖负控

按用户接受的“bounded block-risk 是不同 estimand”方向，新增 [`bounded_block_risk.py`](bounded_block_risk.py) 与 [`d06_bounded_block_risk_diagnostic.py`](d06_bounded_block_risk_diagnostic.py)，报告为[图文 calibration v4](../../results/optimize_gaussian/d06_bounded_block_risk_cpu_20261125_v4/README.md)。RNG seed=`20261125`，协议 JSON 同时存入分方法 planned/valid/failed/abstained 总数与关键覆盖/功效摘要；源与 artifact SHA-256 均复核匹配。定义每个**配对宏块**的有界分数

`X[b,a]=(1/4) Σ_{t=2..5} min((q[b,a,t]-1)^2, 1) ∈ [0,1]`，`μ_a=E[X[b,a]]`，

与 `D04 R_a=mean_t{Var_boot(q_a(t))+|E_boot(q_a(t))-1|²}` 不同，不能替换或混报。保持用户选定 `F=2`、`r_star=10/9`。每个比较直接检验配对差 `D[b]=X[b,comparator]-r_star X[b,W]` 是否正，同时要求 `μ_W` 的单侧下界大于 0；总 `α=0.05` 平均分给两个比较和一个共享正分母界（每界 `δ=1/60`）。Hoeffding 有界界为保守基线；empirical-Bernstein 候选使用 Maurer–Pontil 2009 Theorem 4，并按观测区间宽度缩放。其数学前提是宏块独立；[原始定理](https://arxiv.org/abs/0907.3740)不支持把相关 HMC 配置块自动视为独立样本。

IID 校准设计覆盖 3 个已知真值有界 DGP、低于/恰在/高于最小效应的三组双比较风险比、`n=200/1,000/5,000/20,000`、每 cell 1,000 个独立 synthetic panels。每方法计划 `36,000` 面板；Hoeffding valid/failed/abstained=`26,371/0/9,629`，empirical-Bernstein=`27,000/0/9,000`。IID 网格中，两方法都在 24 个 null/boundary cells 的合计 `24,000` panels 中观察到 `0` 次家族发布。empirical-Bernstein 的联合下界覆盖在 `n≤5,000` 每格为 `100%`；`n=20,000` 最低格为 `999/1,000`，Wilson 95% 下界 `99.44%`。在两项真实比值都超过 `r_star` 的设计中，它等格平均家族发布率从 `n=5,000` 的 `35.0%`（cell range `1.5%–100%`）升到 `n=20,000` 的 `98.4%`（`95.2%–100%`）；Hoeffding 到 `20,000` 仍无家族发布。该结果表示经验 Bernstein 在 IID 有界 synthetic risk 下兼具高覆盖和一定功效，而 Hoeffding 明显保守；它不等于统计 reviewer 批准，也不表示物理链满足 IID。

依赖负控另外计划每个 lag-1 `rho=0/0.5/0.8/0.9/0.95/0.98` 各 `10,000` 个、每 panel 1,000 宏块。empirical-Bernstein 联合下界覆盖从 `rho=0.8` 的 `98.61%` 降至 `rho=0.9/0.95/0.98` 的 `92.66%/82.22%/77.09%`；最高相关度的 Wilson 95% 区间为 `[76.26%,77.90%]`。Hoeffding 在 `rho=0.98` 也仅 `88.47%` 并大量 abstain。这一负控明确显示依赖会破坏所用有限样本定理的覆盖解释；不能从“块长为 5”或轨迹间隔声称 independence。图同时展示覆盖、false release、功效与依赖敏感性；protocol/source/artifact hashes 全部核对通过。

新增 bounded-risk 专项测试 **9 passed**；本 checkout 的完整 `tests/test_optimize*.py` 为 **97 passed**。当前只交付了候选统计规则和 synthetic calibration，不改写 `research_contract_v1.json` 的 D04 主风险，不接入 production evaluator，不读取 gauge/reference/sealed split，不产生 `physical_score`。

后续顺序：先由独立统计 reviewer 复核“配对对比 + 分母正性 + 三界 Bonferroni”的覆盖逻辑和代码；再正式决定是否将 clipped block-risk 作为新版本 estimand（需保留旧 D04 结果并行报告）。无论该决定如何，真实执行前都需要可审计的独立宏块证明，或另推导并校准适用于 Markov/依赖宏块的修正界；否则 fail closed 为 `ABSTAIN`。之后还要冻结 block 构造、`q` 的 reference-fit uncertainty 传播与 confirmation split，再用独立授权的开发数据接 evaluator。文字流程：`frozen reference/candidates -> paired block q -> bounded score -> simultaneous contrast and positive-denominator bounds -> dependency receipt check -> release or abstain`。

### 2026-11-26：Optimize bounded block-risk 的 optimizer failure 计分与分母

合同已要求每臂失败 run 留在 assigned-arm 分母，但此前 bounded-risk helper 没有定义缺失 `q` 如何与真实 solver failure 区分。现将候选规则补为：若冻结的 optimizer 流程在某个配对宏块中对某臂没有返回 accepted finite candidate（包括预算耗尽或 frozen residual gate 失败），该臂整个宏块记 `X=1`，其它臂照常评分，宏块仍在 `n`；无法归类为 optimizer failure 的非有限/损坏输入不填补、不记作优化损失，runner 必须 `ABSTAIN`。因此 `failed_blocks=0` 表示没有丢弃不可评分观测；已发生的算法失败另按臂计数并作为最大 bounded loss 纳入风险。

[`bounded_block_risk.py`](bounded_block_risk.py) 的 `bounded_block_scores(..., arm_failure_mask=...)` 现在只允许在明确标记失败的整个 arm-block 上接受缺失 `q`，并强制分数为 1；`bounded_block_risk_decision` 报告每臂算法失败数、含任一算法失败的宏块数及仍参与统计的 scored denominator。无失败掩码的 NaN、错误 mask shape/type、或把失败标记为低于 1 的分数都 fail closed。定向代码回归 `17 passed`（包含该 helper 与 bounded-risk diagnostic tests）。

[精确混合敏感度图文](../../results/optimize_gaussian/d06_failure_penalty_cpu_20261126_v1/README.md)用成功风险 `(.04,.08,.075)` 和 303 组 failure-probability × pattern 公式格（planned/valid/failed/abstained=`303/303/0/0`）说明它如何改变两项主比较；公式为 `mu_a=p_fail,a+(1-p_fail,a)*mu_success,a`。例如 trainable-W 独有 `5%` 失败时，两个期望风险比为 `0.909/0.852`；两 comparator 独有 `5%` 失败时为 `3.150/3.031`；三臂同为 `5%` 时为 `1.432/1.378`。这些风险与概率都是图中声明的示意输入，不是训练测得的失败率或统计覆盖结论。此评分仍在 `[0,1]`，但只有独立配对宏块假设成立时才能套用当前浓缩界；HMC 依赖校正、D04 reference uncertainty 与 trainable-arm selection 仍未解决。

文字流程：`预分配 arm + paired macroblock -> solver accepted: four-time clipped loss; solver failed: score=1 -> 保留全臂/全 block denominator -> missing/corrupt source not explained by solver status: ABSTAIN -> apply calibrated bound only after dependence and reference receipts`。当前没有 production solver receipt，主 D04 不变，`physical_score=null`；进入 evaluator 前仍须冻结 residual/timeout 的 failure 判定并校准真实失败过程。

实现后完整 Optimize 测试文件集 `tests/test_optimize*.py` 为 **105 passed**（CPU）；failure-penalty 报告 artifact hashes **4/4**、源文件 hashes **2/2** 匹配。此验证只覆盖计分接口和精确示意公式，不构成 production solver 或失败率测量。

### 2026-11-26：D06 有界 block-risk 的 Markov 依赖备选

独立 macroblock 假设当前没有证据；为此补了一个严格条件化的 Markov 路线，而不是把 HMC 间隔、经验自相关时间或 synthetic coverage 当成独立性证明。实现见 [`bounded_block_risk_markov.py`](bounded_block_risk_markov.py)，解析情景与 known-gap stress runner 见 [`d06_markov_dependence_diagnostic.py`](d06_markov_dependence_diagnostic.py)，[图文报告](../../results/optimize_gaussian/d06_markov_dependence_cpu_20261126_v1/README.md)。

该路线对三项同时事件作 union bound：trainable-$W$ 均值的正分母界，以及相对同预算 SLSQP 与 degree-4 Chebyshev 的两个固定对比。设任一 summand 的 support width 为 `w`，则使用 `Var_pi(f)≤w²/4`、`|f−E_pi f|≤w`；风险均值的 support 是 `[0,1]`，配对 contrast 的 support 是 `[-r_star,1]`。按 Paulin corrected arXiv v5 Theorem 3.11 / Eq. (3.25) 反解两侧 Bernstein 尾概率，再保守地用于 lower bound。若 burn-in 后的**完整 paired-block state** 初始律与 stationary law 的 TV 距离有上界 `δ_TV`，将其对三个事件的并集只支付一次，剩余 `alpha_total−δ_TV` 再平分三界；这对应 Proposition 3.15 / Eq. (3.29)，并需要针对该链和该 burn-in 的可审阅 TV receipt。采用的数学来源：[Paulin corrected arXiv v5](https://arxiv.org/html/1212.2015v5)。

[诊断图](../../results/optimize_gaussian/d06_markov_dependence_cpu_20261126_v1/markov_dependence_feasibility.png)左栏显示 support-only 半径随块数和假设 `gamma_ps` 的变化；144 个公式 scenario 的 planned/valid/failed/abstained=`144/144/0/0`，其中仅 `69/144` 在分母和 contrast 的最乐观支持端点下仍有理论放行空间。对假设 contrast margin `0.01–0.10`，所需 scored blocks 跨声明 gap/TV 网格为 `6,290–24,732,070`；这只是条件样本量，不是项目效应估计。

中、右栏是独立 two-state Markov toy 的已知 gap 覆盖压力测试：`n=250/2,000/20,000`，每 cell 4,000 个 panels，共 `36,000`；已知 `gamma_ps=1/0.36/0.0975`。joint lower-bound coverage 九格全为 `1.000`（每格 Wilson MC 95% 下界 `0.999`）；SLSQP 真比值恰在 `r_star` 时，家族误放行计数 `0/4,000` 每格，Wilson 上界约 `0.10%`。这验证的是实现对给定合成链的保守行为；不验证真实 HMC 链的齐次性、stationarity、gap 或统计 reviewer 的结论。生成器种类和块数覆盖有限，因此这组全覆盖结果不能当成广泛 coverage guarantee。

本轮 `tests/test_optimize*.py` 为 **122 passed**；Markov 报告 payload hashes **7/7**、源文件 hashes **3/3** 匹配，`git diff --check` 通过。D04 原 estimand 不改；bounded block-risk 已被用户接受为并列的不同 estimand，继续校准但不替代 D04。未拿到独立 paired-block `gamma_ps`、burn-in/TV、score-map 与 D04 reference receipts 前，不接 confirmation evaluator。最简流程：`冻结三臂和 bounded score -> 构造配对宏块链 -> 审查 homogeneity + gamma_ps + stationary/TV receipts -> 三个同时下界 -> 两项都通过才可申请下一 gate，否则 ABSTAIN/no release`。当前无真实 solver receipt、无数据授权、无 GPU/QUDA 运行，`physical_score=null`；TODO 保留。

### 2026-11-26 方法选择状态核对与下一步

回查当前 [`research_contract_v1.json`](research_contract_v1.json) 后，旧文中“D04 reference、D06 `r_star`、D11 operator 尚待研究者选择”的话只适用于早期草案，不能再作为当前交接。当前选择是：

- **D04 reference：**独立 E-chain、candidate-blind 的 PP-even/A4P-odd 联合两态谱拟合；主窗 `[3,8]`，`tmin=2,3,4` 与 2/3-state 检查，固定 covariance shrinkage/eigenvalue floor，reference gate 和失败规则均写入合同。E-chain 数据/拟合 receipt 和独立 review 仍为 null；旧 D0–99 单态 gate 失败，故当前风险仍只能是 `diagnostic_only`。
- **D06 主比较：**保留 `F=2`，trainable-$W$ 分别对同预算 SLSQP 和固定 degree-4 Chebyshev；`r_star=10/9`。新增 bounded block-risk 是另一个并列 estimand，用户已接受其不同于 D04；它不能替换 D04，也无需再次询问是否保留。Markov 界只在其 paired-block chain、score map、`gamma_ps` 与 burn-in/TV 收据被独立审阅后才可使用。
- **D11 强谱对照：**合同已记录三维周期空间 `H=sum_i(T_i+T_i^dagger-2I)`、`[-12,0]` 谱域、degree-4 Bernstein controls 到 Chebyshev 的固定映射、`0<=b0<=...<=b4=1`、共同未归一化 `G^2 P4(H) G^2` sandwich；CPU helper 的 U(3) 数学条件与生产 SU(3) identity receipt 分开。该 adapter 仍是 diagnostic schema；生产 links、独立 operator review 和 evaluator 均未闭合。

因此不再让用户重复选择上述默认方法，也不把它们标成已认证。Optimize adapter 已在 PR #6 接入独立 D04/D11 stages 与原子 D06 bundle；为保持该 PR 基于 `main` 可检查，它携带共享 gate 的最小实现，Pion adapter/诊断仍单独在 PR #5。`core/source_integrity.py` 已提供只检查显式路径映射的通用 byte-hash preflight，但尚未连到 Optimize RunSpec/source reader。下一步由独立 reviewer 复核公式、单位与失败规则；owner 仍需提供身份绑定、获授权的 E-reference 与 paired solver receipts。通过 D04 gate 后，才可用固定 RunSpec 做配对训练与确认。160 objective/gradient-call cap、一次预设起点和所有训练/setup 成本计入单任务 walltime 已写入合同；真实硬件时间、设备回收和总成本仍待授权运行。方法和接口细节见[框架扩展图](../../doc/framework_extensibility.md)与本 TODO 文末的 adapter handoff。成功的 metadata gate 不认证任何数据或物理 claim。所有下一步图文都应分开报告诊断单位的 planned/valid/failed/abstained 与物理 lane 状态，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 和 sealed split closed。

### 2026-11-26 D06 bounded-risk Markov 校准扩展：非可逆多态链

在早先的两态 reversible known-gap 压力测试之外，新增 [`d06_markov_multistate_diagnostic.py`](d06_markov_multistate_diagnostic.py) 与[图文报告](../../results/optimize_gaussian/d06_markov_multistate_cpu_20261126_v1/README.md)。它使用 19 态定向 cycle 加 uniform refresh：平稳分布为均匀分布，链非可逆；在零均值子空间上是缩放酉移位，因此 `gamma_ps=1-(1-eta)^2`，程序同时从转移矩阵 singular spectrum 数值复核。分数 map 取满 `[0,1]` 支持：trainable-W 风险精确为 `9/19`，SLSQP 为 `10/19`，其 paired contrast 恰好在 `r_star=10/9` 边界；Chebyshev 风险为 1，提供正对照 contrast `9/19`。TV=0.02 情景使用精确混合初始律 `nu=(1-rho)pi+rho*delta_0`，并把 TV 一次性从 family alpha 扣除。

12 个预设 cell（3 个 gap × 2 个 block 数 × 2 个初始 TV）共 14,400 个 panel、158,400,000 个 scored paired macroblocks，planned/valid/failed/abstained=`14400/14400/0/0`；没有排除链或 panel。所有 cell 的联合下界覆盖率均为 1.000，Wilson Monte Carlo 95% 区间均为 `[0.9968,1.0000]`；SLSQP 恰在阈值时没有 family release，最大 Wilson 上界为 0.0032。正对照的 Chebyshev 下界随 `gamma_ps`、样本量及 TV 变动，图中显示了误放行控制与可用性损失的权衡。报告还用同一实际路径对照公共 decision helper 与批量计算，数值一致；协议及图表产物 SHA-256 已记录。

这不是对真实 HMC 的校准证明，也不能给生产链填入 `gamma_ps` 或 TV；全支持界仍非常保守，高覆盖可以伴随低放行力。该结果只扩大了 bounded-risk 路线在一种新的非可逆多态合成族上的诊断覆盖，不替代 D04、candidate-selection 不确定度或独立统计 review。

**接下来的具体工作：**不再复跑两态或这组 19 态生成器的 seed/网格。由未参与实现的统计 reviewer 独立复核 pseudo-gap 推导、Paulin bound 反演、TV 并集校正及 boundary fixture；然后接收身份绑定的 paired-macroblock state/score map、生产链 `gamma_ps` lower-bound 与 burn-in/TV receipts、E-chain reference receipt 和配对 SLSQP/Chebyshev solver receipts。只有这些来源/分割/哈希均通过合同后，才固定真实数据 RunSpec、运行授权的 GPU dry-run 与比较。交付需继续包含风险下界图、calls/time 与成本分解、residual/KKT、failure/abstention 表和完整 denominator。任何输入缺失时保留 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读取 sealed IDs。

### 2026-11-26 共享 evidence schema v2 的 Optimize 接线要求

PR #5 的共享 gate 已升级到 evidence-envelope v2：review 必须同时带 `reviewer_role_claim="independent"`、review scope/receipt hash 和 `independence_claim_sha256`。这些是可审计声明的索引，不验证 reviewer 身份或独立性；Optimize adapter 仍须在 task 层核验 review artifact 与 source bytes。为使 PR #6 能基于 `main` 单独检查，本 PR 携带该 shared gate 的最小 runtime 和 schema tests；PR #5 仍保留 Pion task adapter/诊断。PR #5 合并后应核对共享文件一致性，不能重复解释成两份不同 gate。

适配器应至少构造并分别检查两类 envelope：

1. `D04_reference`：绑定独立 candidate-blind E-chain、PP-even/A4P-odd 两态主拟合与预定窗口/model checks、固定 covariance 规则、reference source/receipt hashes、失败分母和独立审阅 scope。未通过参考门不能生成风险比较的物理解释。
2. `D06_paired_block_risk`：绑定 D-chain 的 paired macroblock state/map、bounded estimand 与 `r_star=10/9`，分别保留 trainable-W vs same-budget SLSQP、trainable-W vs degree-4 Chebyshev 两项对照及各自 multiplicity allocation；训练/优化失败留在 assigned-arm denominator。D06 envelope 不可代替 D04 reference envelope。
3. `D11_operator`：绑定 degree-4 Bernstein-to-Chebyshev controls、生产 SU(3) link provenance、共同 `G^2 P4(H) G^2` 实现和 operator-review scope；CPU U(3) fixture 不满足生产 SU(3) gate。

负例必须覆盖 D04/D06 chain 或 split 串用、reference/score-map/source hash 过期、仅有 self-review、缺独立性声明 hash、160-call denominator 未闭合、任一 comparison 缺项以及 production link 仅有 U(3) unitary 而无 SU(3) receipt。每个 task gate 仍须由 `RunReceipt` 记录 planned/valid/failed/abstained；schema+分母完整最多到 `draft`，缺项进入 `abstained`。当前 E reference、paired solver/Markov receipts、独立审阅及获授权硬件成本均缺，因此本项不生成 score，不开放 sealed split，也不执行真实 W/GPU 工作。

文字流程：`独立 E-chain D04 拟合与 source/review 核验 -> D04 reference gate -> D06 paired-block map 分别比较 SLSQP/Chebyshev 并计入失败 -> D11 SU(3) operator receipt -> 两项独立比较的误差界与成本 -> RunState draft 或 abstained`。D04 不通过即停止物理解读；D06 任一 planned arm 缺失不删分母；D11 只有 CPU U(3) fixture 时拒绝生产门。

本轮联合复跑 `tests/test_optimize*.py tests/test_wilson*.py`：**184 passed**。仅为 CPU 软件/合同回归；不证明 E reference、真实 Markov gap/TV、GPU 成本或物理 score。

PR #6 当前的 `apply_evidence_bundle_gate` 把 D06 的 SLSQP、Chebyshev 与 trainable-W envelopes 及共同正分母作为一个 statistical bundle 原子校验；D04 reference 与 D11 operator 仍走各自 stage，避免一项通过后误表示全合同通过。只有合同规定不同链时才要求 chain identity 不碰撞；这仍不证明统计独立。

### 2026-11-26 Optimize task adapter 接线与剩余边界

当前 PR #6 携带共享 evidence schema v2 的最小实现，使本 PR 可直接从 `main` 检查；完整 Pion task adapter/诊断仍单独留在 PR #5。本任务新增 [`evidence_adapter.py`](evidence_adapter.py)：

- `apply_optimize_d04_reference_gate` 绑定独立 E-chain、D04 joint PP/A4P map、固定来源/审阅/授权收据与 6 个 planned fit variants（3 个 `tmin` × 2/3-state）。它逐项检查相对质量误差 `<=0.05`、最小 GOF `p>=0.01`、最大 channel/window/model shift `<=2.5` paired SE、无 boundary hit；任一未运行、失败或摘要 hash 不符即 abstain。
- `apply_optimize_bounded_block_risk_gate` 仅接收用户接受的**并列 bounded estimand**，原子绑定 SLSQP、degree-4 Chebyshev、trainable-W 三 envelopes 与一个 paired chain。它检查 clipped-score/contrast maps、共享预算计划/成本账本 hash、共享 `gamma_ps`、burn-in/TV、`F=2` 两个 contrast 加共享正分母的三项 alpha、宏块分母 `N` 和 assigned-arm 分母 `3N`。`N` 不在 adapter 中预填；统计结果仍只到 draft，D04 原风险比没有被它替换或宣称已校准。
- `apply_optimize_d11_operator_gate` 绑定生产 link manifest、SU(3) provenance、以单调 Bernstein controls 经固定 exact dyadic transform 表示的 degree-4 Chebyshev operator、`[-12,0]` support 与逐例 operator summary。只有 CPU U(3) fixture 或 synthetic split 会拒绝；metadata 完整仍只到 draft。

文字流程：`D04 E-chain manifest -> 六种预定 joint-fit variant + reference summary gate -> reference draft/abstain`；`D11 production link/SU(3) receipt -> operator cases + spectral/Clenshaw checks -> operator draft/abstain`；`D06 paired macroblock score matrix -> SLSQP/Chebyshev 对照 + trainable-W 分母 -> gamma_ps/TV 校正后的三项 Markov lower bounds -> statistical draft/abstain`。每条通过都不等于 source bytes 已验证、reviewer 身份已认证或物理 score 已通过。

本轮 task-adapter fixtures：D04 `reference_fit_variants=6/6/0/0`；D11 `operator_cases=2/2/0/0`；D06 `paired_macroblocks=4/4/0/0`、`assigned_arm_runs=12/12/0/0`。另有 p 值阈值、摘要 hash、缺 SU(3)、封存 split、TV 超 alpha、缺 comparison route 等 fail-closed 负例。`tests/test_optimize_evidence_adapter.py` 为 **5 passed**。这些是合成 schema/摘要 fixtures，数字不是 E-chain 拟合、真实 D06 样本或生产 link 测量。

通用字节身份前置现在由 [`core/source_integrity.py`](../../core/source_integrity.py) 的 `verify_source_bytes` 提供，并由 `core/evidence.py` 的 `apply_evidence_gate_with_source_bytes` / bundle variant 在 metadata gate 前调用：只散列调用方明确映射、位于指定 root 下的相对路径；planned denominator 保留未映射/缺文件为 abstained、hash mismatch/越界路径为 failed。专项临时文件测试 **6 passed**，与 RunState gate 集成测试另计于 shared evidence suite。通过字节 gate 也最多到 `draft`；它只证明本次读到的字节与给定 hash 一致，不证明 hash 的授权来源、数据独立性，也不锁定文件后续不变。尚未接入 Optimize RunSpec/真实 source reader，本轮未打开任何物理输入。

**继续工作：**独立统计/物理 reviewer 需复核 D04 六项 fit gating、D06 paired state + pseudo-gap/TV union bound、D11 operator 维度/边界/舍入与 SU(3) 证据范围；软件侧将 source-byte gate 接到实际 RunSpec/source reader，并验证 receipt 指向的 bytes 与文件清单一一对应。随后仍需经过授权的真实 E-reference、paired solver/失败/成本 receipts、实际 `train.main` evaluator 接线。D04 reference、D06 Markov gap/TV 与真实 solver 输入均未提供；当前不训练 W、不测 GPU、不打开 sealed IDs，保持 `NOT_READY/UNCERTIFIED` 和 `physical_score=null`。所有后续报告继续保留 planned/valid/failed/abstained 分母，并提供图或文字数据流/决策流程。


### 2026-11-26 Optimize task adapters 的 source-byte 默认门

本次把 source-byte 检查从 shared helper 推进到三个 Optimize adapter 的实际 gate 调用点：D04/D11 单 envelope 接受 `source_root + source_paths`，D06 接受同一 root 下按 route 分开的 `source_paths_by_envelope`。默认 `require_source_bytes=True`；没有 root 或路径映射即进入相应 stage 的 `abstained`。即便调用方显式给出 `require_source_bytes=False`，也只有在 root 和 paths 都未提供时才走 metadata-only 分支；这是 synthetic fixture 的显式选择。若路径映射提供不完整，shared verifier 会按所有注册 source hashes 计计划文件，并将缺路径/文件记为 abstained、字节不匹配或越界路径记为 failed。全量字节一致后仍只到 `draft`。

文字流程：`RunReceipt + task envelope/source hashes -> task-specific contract checks -> explicit root/path map -> 每个 source hash 逐文件 SHA-256（planned = 注册的 source-hash 项数；valid/failed/abstained 按实际文件计） -> shared schema gate -> draft 或 abstained`。D04 的 E-chain/reference/fit/review/authorization 文件、D11 的 link/operator/kernel/SU(3)/review/authorization 文件、D06 三路的 score/chain/gap/TV/budget/cost/review/authorization 文件均须由调用方明确给出相对路径；不会由 adapter 猜文件位置。

新增三项默认拒绝测试分别覆盖 D04、D11、D06；缺路径时对应 source-file P/V/F/A 分别为 D04 `8/0/0/8`、D11 `7/0/0/7`、D06 `30/0/0/30`。另有 D06 三路 bundle 的正向字节映射，30/30 通过；篡改共用文件后为 `30/3/27/0` 并原子 abstain。Optimize adapter suite 为 **9 passed**，与 Wilson adapter suite、共享 evidence 和 source-integrity suite合计 **44 passed**；整个 checkout CPU suite **276 passed**，Optimize/Wilson test 文件组合 **202 passed**。这些 task-level source 文件均为临时 synthetic bytes，不是实际 source-map 或生产收据。任何完整 byte map 也仅证明本次读取字节与调用方提供 digest 一致，不验证 hash authority、reviewer 身份/独立性、物理内容或读取后的不可变性。

仍未把实际 RunSpec/source reader 接到这些参数，因此当前不能声明 receipt 与程序真正读取的输入文件一一对应。下一步软件工作是由 task evaluator 在同一读取事务中导出真实文件清单、hash 和相对路径映射，再对新增接线做正例、丢失文件、hash mismatch、root escape 和 receipt/reader 不一致测试。独立 reviewer 还需复核 D04/D06/D11 的物理与统计门；E-reference、paired solver、Markov gap/TV、SU(3) production links 与授权成本 receipts 未到位前，不运行真实训练或 GPU、不读 sealed split。`NOT_READY/UNCERTIFIED`、`physical_score=null` 保持不变。


### 2026-11-26 实际读入器目标盘点

对当前 PR #6 checkout 的只读代码检索确认：`tasks/optimize_gaussian/draft_plan.py` 只生成 `DRAFT_NO_LAUNCH` 的泛型 TaskSpec/RunSpec，`data={}`、`launch_allowed=false`；其内嵌说明明确指出本 checkout 没有 `tasks/optimize_gaussian/runspec_builder.py`、task worker 或 `train.main`。因此当前没有可供 source-byte adapter 接入的 Optimize production reader/evaluator。前述新 adapter 已让 gate API 默认 fail closed，但并未把 envelope 哈希映射绑定到真实输入读取过程。

文字诊断：`当前合同/草案 + 源码 hashes -> 空 data map -> no worker/runner -> no source files opened -> D04/D06/D11 证据 gates remain abstained`。下一软件阶段不是把任意路径传给 adapter，而是先恢复/实现经 review 的 Optimize evaluator 和 RunSpec builder，再让同一个 reader 产出输入 bytes、manifest、逐文件 hashes 与 adapter paths；以 CPU fixtures 覆盖 reader/gate 清单一致、缺文件、内容变化与失败 arm denominator。此盘点只读代码和文件清单，物理读取分母 `0/0/0/0`，没有训练/GPU 或 sealed 数据访问。

### 2026-11-26 同一 source snapshot 供 reader 与 evidence gate 复用

为消除“先 hash 文件、随后 evaluator 再打开路径”之间的竞态，shared [`core/source_integrity.py`](../../core/source_integrity.py) 新增 `capture_source_snapshot` / `SourceByteSnapshot.read_bytes` / `verify_source_snapshot`。它逐个读取显式映射文件一次，只保留匹配 caller digest 的不可变 `bytes`；默认总量上限 64 MiB，超限记 failed，不把大测量数组悄悄复制进内存。Optimize D04、D11 单 envelope 与 D06 三路 bundle gate 现在都可接收这个 snapshot；source verification 显示 `read_mode=immutable_snapshot`，bundle 仍一次性转移或 abstain。

文字流程：`expected source hashes + 显式 root/path -> capture each file once -> task reader parses snapshot.read_bytes(name) -> 同一 snapshot 交给 task gate 重算 byte hashes -> 全匹配最多 draft / 任一缺失、hash mismatch 或超限则 abstain/failed`。CPU 负控在 capture 后覆写原路径，D06 三路仍为 `30/30/0/0`；D04 与 D11 不完整 snapshot 分别 `8/0/0/8`、`7/0/0/7` 并 abstain。Optimize/Wilson adapter 与 shared evidence/source-integrity 聚焦测试 **52 passed**，PR #6 完整 CPU suite **284 passed**；均为合成 byte fixtures，未读真实输入。

范围边界：目前 adapter 仍接受独立传入的 summary，path-only 兼容入口也仍存在；故即使 snapshot gate 通过，也不能单独证明真实 Optimize parser 确实用 `snapshot.read_bytes` 计算了该 summary。此接口降低未来接线的 TOCTOU 风险，但没有补出当前 PR #6 checkout 缺少的生产 reader、D04 E-reference、D06 配对 solver receipts 或 D11 production links。源码调查发现 `fork/dianjun@54f0e97` 的另一个宽范围历史分支包含 `runspec_builder.py`、`worker_runspec.py`、`train.py` 等实现；它与当前 PR #6 分支大量分叉，未直接 cherry-pick，以免一并引入不相关的框架/任务状态。旧段落中“reader 已接到 train.main”的记录指向该分支历史，不代表当前 PR #6 HEAD。

下一步：在当前合同审阅后，按模块审计兼容依赖，只移植最小的 CPU RunSpec/source reader；reader 必须从同一 `SourceByteSnapshot` 解析它实际使用的 manifest、score matrix、solver receipts 和 operator inputs，并由 adapter 测试反向核对解析对象与 snapshot bytes。先补 content mismatch、路径映射/manifest 不一致、snapshot 64 MiB 边界、失败 arm 分母和 no-clobber 测试，再重跑完整 CPU suite。现无授权更改数据访问与 `NOT_READY/UNCERTIFIED`，`physical_score=null`，不读 sealed split、不运行 GPU/QUDA。

### 2026-11-26 D06 bounded-risk q-matrix snapshot reader

新增 [`source_reader.py`](source_reader.py)，给用户接受的 bounded block-risk estimand 增加一个有限的、可运行 CPU source reader：从 caller 已捕获的 `SourceByteSnapshot` 读取唯一命名 NPZ，不回退到 path；文件只接受精确 schema，split 必须显式是 calibration 且不能含 gap/validation/holdout/sealed/confirmation；宏块 ID 严格递增且唯一，arm 顺序固定为 trainable-W / same-budget SLSQP / degree-4 Chebyshev，时间顺序固定为 `(2,3,4,5)`。逐块调用既有 `bounded_block_scores`，只有已声明 solver failure 的 arm 可含非有限 q，且按合同计损失 1；其它坏 q 保留为失败 macroblock，不能静默删行。完整结果接入既有 bounded-risk reducer，并回报 source、macroblock 与 assigned-arm 三种分母。

文字流程：`显式 D06 calibration snapshot -> NPZ schema/split/ID/arm/time preflight -> q[block,arm,t] -> failure arm 记损失 1、其它无效块计 failed -> bounded-block reducer -> diagnostic only`。合成捕获后改写原文件仍读 snapshot：source `1/1/0/0`，macroblock `12/12/0/0`，assigned arm-run `36/35/1/0`；损坏非失败臂使分母变为 `12/11/1/0` 并整块弃权，错 arm 顺序也拒绝。`tests/test_optimize_snapshot_reader.py`、D06 adapter 与 bounded-risk tests 定向套件 **27 passed**。这些是合成 bytes；没有 E/D 物理输入、生产求解器或独立链读入。

本段记录 q-matrix reader 初版时的边界：当时它只读已生成矩阵，reader 的 reducer 结果尚未由 adapter 重算；这些软件项随后已由文末“D06 同快照 reader 到原子 evidence gate 的接线核验”完成。当前分支仍没有 production Optimize RunSpec/worker、D04 原始 E-reference evaluator 或 D11 production-link evaluator，因此此历史 reader 仍不能生成真实配对 solver outcomes、reference draws、成本表或物理 evidence。后续只可在 reviewed evaluator contract 下完成这些 reader/RunSpec 接线，并通过同源 snapshot fixtures 验证；真实 E-reference、paired solver/cost/gap-TV/SU(3) receipts、独立审阅和授权仍是生产门。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读 sealed split、不运行 GPU/QUDA。

### 2026-11-26 D06 reader 与统计合同方法一致性修正

复核上述 reader 后发现原实现调用 i.i.d. `bounded_block_risk_decision` 的 empirical-Bernstein helper，而 D06 envelope/合同冻结的是 corrected Markov pseudo-gap Bernstein；即使两者对同一个 bounded score 计算，适用假设也不同。现已改为直接调用 [`bounded_block_risk_markov.py`](bounded_block_risk_markov.py) 的 `bounded_block_risk_markov_decision`，并将三 route envelope 的共同 `gamma_ps_lower`、`tv_bound_after_burn_in` 与 paired-macroblock burn-in 输入计算。方法名只能是合同规定的 `corrected_markov_pseudo_gap_bernstein`；依赖参数无效、缺失或三条 route 不一致会弃权。仅当输出为 `CONDITIONAL_MARKOV_PASS_BOTH_COMPARISONS`（正分母下界与两个 `r_star=10/9` 对比同时通过）才调用后续 byte/envelope gate；条件 no-release 或 gap/TV 不可用时不再推进到 draft。

reader 现在还从同一 snapshots 严格解析 `optimize-paired-macroblock-chain-receipt-v1`、`optimize-markov-gap-receipt-v1` 与 `optimize-initial-law-tv-receipt-v1` 三种 JSON 收据；要求 paired routes 捕获完全相同的 bytes，核对 chain/split/review hash、完整 block IDs、arm/time order、5-config block length、gamma、TV 和 burn-in，再把该 receipt denominator 单列为 planned/valid/failed/abstained。合成 positive 的 receipt 分母=`3/3/0/0`；改写且重哈希 gamma 收据而保留 envelope 数值的负控为 `3/2/1/0`，拒绝 draft。

测试正控为 synthetic `N=2,000`、`gamma_ps=1`、`TV=0.001` 的支持界算术，arm-run planned/valid/failed/abstained=`6000/5999/1/0`；负控覆盖共同风险下 effect no-release、三个 route 的 Markov 参数不一致和收据内容/envelope 不一致。reader/evidence adapter 聚焦套件 **20 passed**；本轮 PR #6 checkout 完整 CPU suite **295 passed**。上述测试不测链、不证明 gap/TV receipt 正确，也不证明 Markov 假设成立；独立 review hash 与 byte equality 不认证 receipt 的数学推导、签署者身份或独立性。文字流程：`q-matrix snapshot + chain/gap/TV JSON receipts -> bytes/schema/identity/denominator reconciliation -> contract-selected Markov support bound -> both effect LCBs + positive denominator -> conditional pass 才进入 byte/envelope draft；否则 ABSTAIN`。

本修正避免把 i.i.d. 结论误标成 Markov，但并未修复 receipt semantics：真实 gap/TV receipt 的 schema/parser、独立 reviewer、E-reference uncertainty、生产 paired solver/RunSpec 和 source-reader authorisation 仍待完成。D04 squared-risk-ratio 保持独立，真实项目继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed splits closed，不运行 GPU/QUDA。

### 2026-11-26 历史 Optimize runner 的兼容性审计

只读检查历史对象 `fork/dianjun@54f0e97` 的 `runspec_builder.py`、`worker_runspec.py` 和 `train.py` 后，不将旧 runner 直接恢复到当前 PR #6。旧 RunSpec 是 `optgauss-worker-runspec-v2`，入口固定为 `python -m tasks.optimize_gaussian.train`；builder 按旧 `fit/dev_val/test` ID ranges、seed 列表、cache/validation manifests、`reference_bootstrap`、可选 `reference_path` 及 Pion propagator receipt 绑定整套文件。旧训练入口仍通过路径打开 protocol、gauge/cache、reference/bootstrap 并写 `results.json`、`manifest.json`、`data.npz`；worker 在启动前核对路径哈希并提供进程组 hard-timeout，但对训练子进程实际读取输入没有共享 `SourceByteSnapshot`，因此旧文件哈希 preflight 与 parser 读取之间仍存在内容竞态。

与当前合同不兼容的关键处：当前 D06 的输入单位是明确 calibration split 上的 paired macroblock `q[block, arm, t=(2,3,4,5)]`、三臂固定顺序、已声明失败臂记损失 1、corrected Markov pseudo-gap Bernstein 及同一 captured bytes 内的 gap/TV/burn-in 收据；旧 runner 的 `dev_val/test`、bootstrap-risk 与 learned-smear训练/测试路径没有实现这套同一 snapshot 的分母与 Markov gate。当前 D04 E-chain candidate-blind PP/A4P 联合 reference 和 D11 degree-4 SU(3) operator证据也没有由旧 RunSpec/训练器闭合。旧 `SOURCE_PATHS` 未绑定当前 `source_reader.py`、`bounded_block_risk_markov.py`、`evidence_adapter.py` 与研究合同。因此整段移植会造成“旧程序成功运行”被误读成满足新合同；只可借鉴其进程监督设计，不能复用旧 task protocol 或声称它是当前 evaluator。

文字流程：`历史 RunSpec hashes -> 路径式 train.main -> 旧 fit/dev_val/test 与 bootstrap objective` 与当前 `D06 immutable snapshot q-matrix + chain/gap/TV receipts -> Markov bound` 在读取事务、split 语义和统计 estimand 上不相接；本轮静态审计 planned/valid/failed/abstained=`3/3/0/0`（三个旧模块 inspected），物理文件读取=`0/0/0/0`。继续软件接线应实现新协议的 evaluator/parser并从同一 bytes snapshot 派生 q 矩阵、失败分母、receipt 摘要和证据摘要；旧 runner 仅作 hard-timeout 参考。不得为满足“有 runner”而重建旧 `train.py` 或访问真实/封存输入。

本次 Wilson reader 的全仓 CPU 回归为 **299 passed**；这验证软件行为，不解决 E-reference、真实 gap/TV receipt、paired solver/cost、D11 SU(3) 审阅、production RunSpec 或授权。状态仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 immutable NPZ 的解压预算预检

`SourceByteSnapshot` 限制的是被捕获的压缩文件总字节，但 `.npz` 是 ZIP 容器，单靠压缩字节上限不能限制 NumPy 解包/分配的数组大小。新增 [`core/npz_safety.py`](../../core/npz_safety.py)：在 `numpy.load` 前检查 ZIP 成员数/重复名/路径、每个 NPY header 的 shape 与 dtype、header 推出的 payload 长度和总 uncompressed bytes；拒绝 object array，默认解压预算 64 MiB。当前 Optimize D06 q-matrix、Wilson C-calibration loop matrix 与 retrospective C-development snapshot parser 均先走此检查。超预算数组不进入 NumPy 分配路径。

文字流程：`压缩 snapshot bytes -> ZIP central-directory / NPY header 预检 -> 64 MiB 解压预算与实际成员长度相符 -> 才允许 numpy.load -> task-specific schema/hash/split gate`。新 synthetic regression 覆盖正常压缩 NPZ、低压缩率膨胀拒绝、header 声称巨大 shape 但 payload 不足、object dtype 和重复成员；Optimize reader 与 Wilson reader 的 immutable snapshot 路径仍复用同一 captured bytes。当前 PR #6 定向 source/Optimize/Wilson suite 为 **33 passed**，全仓 CPU suite **305 passed**。物理输入读取仍 `0/0/0/0`，没有读取 loop/GEVP/thermal 或 sealed data，也没有 GPU/QUDA。

限制：64 MiB 是 parser 的内存保护默认，不是物理数据完整性或来源证明；高于该预算的未来谱/相关函数输入应另做有界流式 reader 与显式审阅，不应调大上限绕过。JSON summary 和非 NPZ source 仍由各自 parser 负责；此改动不补 C/F production exporter、q/h/x 推导、D04 reference 或 Optimize solver receipts。所有 lane 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-26 DRAFT 计划的读取依赖闭合

复核发现 `source_reader.py` 已 import `core.npz_safety`、`core.source_integrity`、bounded-risk reducer 与 Markov 界，但 no-launch draft 的 `source_hashes` 没有完整列出这些可改变读入/风险结果的模块，报告快照也没有随附全部依赖。现已扩展 `draft_plan.py` 的依赖表和报告快照，纳入 core I/O/receipt/spec/state/source-integrity/NPZ-safety，以及 bounded-risk/Markov、candidate、Chebyshev、risk-statistics 和 q-matrix reader。

文字流程：`D04/D06/D11 contract + reducer/reader/integrity/parser/core schema sources -> SHA-256 dependency map + source snapshots -> DRAFT_NO_LAUNCH`。新增报告测试逐项校验 artifact hashes，并确认 `core/npz_safety.py` 与 `core/source_integrity.py` 的 snapshot 存在；focused Optimize + snapshot + integrity suite **19 passed**，PR #6 全仓 CPU suite **306 passed**。这改善源码可追溯性，不产生新的 D06 scores、gap/TV receipts、D04 reference draws、SLSQP/learned-W 比较或 GPU evidence；planned physical gates 仍 `5/0/0/5`，sealed split 不读，`physical_score=null`。

### 2026-11-26 Optimize no-launch draft 绑定 learned-W 原型身份

复核 PR #6 的 `draft_plan.py` 时发现一个来源图缺项：TaskSpec 已声明 `trainable_W` 为主臂，却未在 `source_hashes` 或复制的报告源码快照中绑定其实现依赖。现将 [`trainable_w.py`](trainable_w.py) 与 [`features.py`](features.py) 同时加入哈希依赖表和 no-launch 报告快照，报告文案明确说明这只是 CPU coefficient/operator prototype，其 coefficient-MSE 目标不是选定物理 risk，也没有接到生产训练臂。随后又将改变 D04/D06/D11 gate 行为的 `evidence_adapter.py`、`core/evidence.py` 和 `core/receipts.py` 加入同一依赖图与快照。这样后续审阅者能区分“方法合同里列了 trainable-W”与“已绑定某个可审查的参数化和证据门版本”，同时避免把原型写成已完成的公平风险对照。

文字流程：`selected F=2 + D04/D06/D11 contract -> hash trainable-W/features + reducers/readers + task/shared evidence gates -> copy exact sources into DRAFT_NO_LAUNCH report -> no production objective/solver/data => all physical gates remain abstained`。`tests/test_optimize_draft_plan.py` **2 passed**，覆盖依赖哈希键与生成报告快照；包含 gate-dependency 补丁后的完整仓库 CPU suite **315 passed**、Wilson 定向 suite **88 passed**。这一改动不运行模型、不生成新 paired score，不改变同预算 SLSQP 和 degree-4 Chebyshev 两项对照，不打开 sealed IDs，不启动 GPU/QUDA；D04/D06/D11 与 physical score 仍未就绪。

### 2026-11-26 D06 同快照 reader 到原子 evidence gate 的接线核验

前面“reader 结果还未被 adapter 用来重算/比对 envelope 统计字段”的软件缺口现已在当前分支闭合：`apply_bounded_block_risk_snapshot_gate` 从三个 route 的同一 captured NPZ bytes 重新计算 paired block scores、Markov support bounds 和 arm-failure 分母；同一快照里的 chain/gap/TV JSON receipts 会逐字节跨 route 对齐，再检查 chain/split/review identity、全部 block IDs、固定 arm/time 顺序、block length、gamma、TV 与 burn-in。receipt macroblock/arm-run 分母必须与解析矩阵一致，且 corrected Markov pseudo-gap Bernstein 的 trainable-W 下界、两个既定对照下界和正分母门全部通过后，才调用同一 snapshots 上的 source-byte bundle gate。输入损坏、分母错配、任何条件界不足或 source byte 缺失均进入 `RunState.abstained`；成功 synthetic fixture 也只到 `draft`。

文字流程：`同一 score-matrix + chain/gap/TV snapshot -> NPZ/schema/split/ID/arm/time 检查 -> 三臂 bounded scores 与 Markov 界重算 -> receipts/分母逐项交叉核对 -> 同一 snapshots 原子 source-byte gate -> draft 或 ABSTAIN`。集成正控为 **2,000** synthetic paired macroblocks：每 route reader=`1/1/0/0`，每 route blocks=`2000/2000/0/0`，assigned arm-runs=`6000/5999/1/0`，Markov receipts=`3/3/0/0`，source files=`30/30/0/0`；其中一个预先声明失败的 SLSQP arm 仍按 loss 1 计入完整分母。错 receipt denominator、route-specific gamma、gamma receipt 与 envelope 不一致、以及无法越过效应门的负控均 fail closed。当前 checkout 定向 `tests/test_optimize_evidence_adapter.py tests/test_optimize_snapshot_reader.py` **21 passed**。这些值全部来自合成 NPZ/JSON；`DRAFT_PENDING_TASK_VALIDATION`、`certified=false`、`physical_score=null`。

这项接线取代本 TODO 较早的“reader 输出尚未由 adapter 重算”段落，但不等于真实 Optimize evaluator 已接通：当前分支仍无 production RunSpec builder/worker 或训练入口；D04 summary、D11 operator summary 仍是调用方传入且没有基于生产原始输入的同快照 evaluator。下一步只可在独立审阅后的新 evaluator 协议下补这些 parser/receipt 接线；真实 E-reference、paired solver/cost、gap/TV 与 SU(3) production receipts 以及数据/GPU 授权未到前，不训练、不启动 GPU、不读 sealed splits。trainable-W vs 同预算 SLSQP 与 trainable-W vs degree-4 Chebyshev 两项比较继续并列保留。

### 2026-11-26 D04/D11 summary 的同快照解析与 digest 自引用修正

本轮推进了上一段遗留的软件边界：D04 `reference_summary` 与 D11 `operator_summary` 现在可由 gate 直接从传入的 `SourceByteSnapshot` 读取，不再信任旁路传入的 summary 对象；若调用者同时传入的 summary 与捕获 bytes 解析结果不一致，gate 会 abstain。新 JSON reader 拒绝重复 key、NaN/Inf 和非 object 根。另修正一个此前无法满足的合同：summary 不可能在自身文件中保存“等于完整文件 SHA-256”的字段，因为添加该字段会改变文件 hash。现改用 `summary_content_sha256`，对去掉此字段后的 canonical JSON 内容计算；源文件的完整 SHA-256 仍独立由 source map 和 immutable snapshot 检查。

文字流程：`同一 SourceByteSnapshot -> strict JSON decode -> 读取 D04/D11 summary -> canonical content digest/schema 检查 -> task-specific fit/operator gate -> 原始文件 SHA-256 gate -> draft 或 abstain`。真实合成快照中 D04 source files `8/8/0/0`、D11 `7/7/0/0`，均只进入 `DRAFT_PENDING_TASK_VALIDATION`；缺文件仍 `ABSTAIN_SOURCE_BYTES`，summary 冲突或内容 digest 错误 fail closed。定向 `tests/test_optimize_evidence_adapter.py tests/test_optimize_snapshot_reader.py` **27 passed**；Optimize 全集 **150 passed**；PR #6 全仓 CPU suite **344 passed**。这些是 synthetic JSON/source fixture，summary content hash 不证明签发者身份或物理内容。

与这次 reader 代码同步生成了新的[data-free RunSpec 草案报告 v7](../../results/optimize_gaussian/draft_plan_20261126_v7/README.md)：20 个 artifact/source hashes 全匹配，schema plan=`1/1/0/0`，physical gates=`5/0/0/5`，data inputs=`0/0/0/0`，`launch_allowed=false`。报告的文字流程把 D04/D11 summary-byte parser 标为 metadata 接线，并明确没有原始 correlator fit 或生产 link/operator evaluator。

此项关闭的是 D04/D11 summary 的路径旁路与自哈希不可能性，不等于实际 evaluator：manifest/envelope/run receipt 仍未由当前 production RunSpec 从读取事务生成；没有真实 E-chain correlator parser/六种 joint fit、D11 production SU(3) link/operator evaluator、独立审阅或 source authorization。下一步仍需按 reviewed contract 实现真实同快照 evaluator，并用输入清单一致、content mismatch、缺文件、hash mismatch、root escape 与 denominator 边界 fixtures 验证；在真实 E-reference、paired solver/cost、Markov gap/TV、SU(3) receipt 与授权到位前，不读 sealed IDs、不启动 GPU，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。两项 Optimize 比较仍并列为 trainable-W vs 同预算 SLSQP 和 trainable-W vs degree-4 Chebyshev。

### 2026-11-26 GEVP diagnostic 之前的跨 PR 兼容性复核

在 PR #6 文档收尾提交 `a838eda` 上重新运行 `PYTHONPATH=. pytest -q`：**317 passed**（完整 CPU suite）。另将 PR #5 当前 tracked HEAD 放入临时归档，仅覆盖成 PR #6 的 `core/specs.py` 后运行完整 Pion suite：**257 passed**；临时目录已删除，Pion 工作树未改写。两个分支选定共享模块中，`core/evidence.py`、`core/receipts.py`、`core/source_integrity.py`、`core/npz_safety.py` 与 evidence/receipt tests 内容逐字一致；`core/state.py` 的差异仅为相同状态转移集合的排版；`core/specs.py` 的差异是 PR #6 新增 split-range 校验与 Optimize operator-contract 名称，Pion overlay suite 验证了向后兼容。`test_source_integrity.py` 的跨分支差异仅是 import/空行排版。

这只降低当前 shared TaskSpec/gate 的代码整合风险，不代表 PR 已合并或 GitHub 报告 mergeable；PR #5/#6 当前均无 checks，mergeability 为 `UNKNOWN`。此次 suite 是 CPU 软件回归，没有读取真实 E/D/solver/operator 输入，也没有改变任何物理 gate；生产 RunSpec/evaluator、独立 review、授权 receipts 和 `physical_score` 仍未完成。

### 2026-11-26 PR #6 后续全仓回归快照

在新增 Wilson 固定 `L={6,8,10}` MBB 敏感度图文包后，PR #6 当前提交 `773468acf1f1ce6fce824dd8aa207383a3a7d3e1` 的全仓 CPU suite 为 **419 passed**；Optimize 源文件与方法合同未在该提交中改变。该回归不关闭本 TODO 中 D04 E-chain evaluator/reference、D06 获准 paired solver/gap-TV receipts、D11 production SU(3) link/operator evaluator/独立审阅等事项；仍保持两项既定比较、`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed data closed。

### 2026-11-27 D04 reader 来源指纹和报告快照一一对应

检查 no-launch 草案报告时发现 `d04_raw_reference.py` 已提供同快照的 raw PP/A4P parser 与六个拟合变体，但此前不在 `TaskSpec.dependencies` 哈希表/报告快照中；并且 source hash map 与复制到报告中的文件清单由两份独立映射维护，`contract.py` 与 `kernels.py` 也有已登记 hash、未保留 snapshot 的缺口。现用一个 `_source_paths()` 作为哈希和快照的共同清单，报告构建前从同一映射捕获所有依赖 bytes，并检查每个捕获字节的 SHA-256 与计划 hash 一致；不匹配时在创建输出目录前停止。D04 raw reader 加入该清单，报告正文与机器可读 `text_flow` 标明它只输出 fit diagnostic，不产生 dependence-aware error 或 gate-ready reference。

新版[no-launch 草案报告 v8](../../results/optimize_gaussian/draft_plan_20261127_v8/README.md)包含 source dependencies/snapshots `21/21` 一一对应，artifact hashes `23/23` 匹配；schema plan `1/1/0/0`，物理 stages `5/0/0/5`，data inputs `0/0/0/0`，`launch_allowed=false`。`tests/test_optimize_draft_plan.py tests/test_optimize_d04_raw_reference.py` **9 passed**；本轮 PR #6 全仓 CPU suite **436 passed**，`git diff --check` 通过。新增验证只确保哈希清单与随附源码快照一致，不证明 D04 数据来源、fit coverage 或 E-chain 参考有效。

下一步保持范围在同快照 D04 evaluator：review fit window/channel/sign conventions，补依赖感知 mass error、PP/A4P/window/model 的 paired-SE shifts 与完整拟合/失败 summary，再由 adapter 从同一 source bytes 检查 summary 与 receipt；需要独立 reviewer 和获准的非封存 E-chain 输入后才能尝试 reference gate。没有这些输入时保留 D04 `NOT_READY/UNCERTIFIED`，不读 sealed IDs、不启动 GPU，两个 D06 对照与 bounded block-risk estimand 不变。

### 2026-11-27 D04 条件性 moving-block bootstrap 与成对拟合位移

为推进上节明确的软件缺口，`d04_raw_reference.py` 现在可选择从同一个 `SourceByteSnapshot` 做 circular moving-block bootstrap；reader 将配置顺序作为输入，但不会把严格递增 ID 当成独立性证明。拟合仍用共享全协方差、固定 PP-even/A4P-odd 符号和三组确定性 multistart。每个重抽样本对六个合同 joint fits、PP-only、A4P-only 共八个拟合使用相同配置索引；成对位移按同一 replicate ordinal 计算，任一拟合失败就记在 pair denominator，未按有效项重新排序。主质量经验 percentile interval 至少要求 90% draw 有效，否则区间级 abstain；`L=1` 是 iid 重抽基线，`L=4,8` 是本轮预选的敏感度值，不是从链估出的 decorrelation scale。

新增[`d04_block_bootstrap_diagnostic.py`](d04_block_bootstrap_diagnostic.py)与[固定 synthetic AR(1) 输入的图文报告](d04_mbb_cpu_20261127_v1/README.md)。输入为 240 个合成两态 correlator rows，真值 `a_t m_0=0.32`、`a_t m_1=0.91`，振幅扰动来自 `rho=0.65` stationary AR(1)；每个 `L=1,4,8` 做 24 draws。三种长度的 primary joint mass interval 分别为 `[0.3199794,0.3199983]`、`[0.3199798,0.3200014]`、`[0.3199821,0.3199964]`，bootstrap SE 为 `5.72e-6, 6.24e-6, 4.41e-6`；每个长度主 fit 为 `24/24/0/0`。除 `L=1, tmin=2, nstates=3` 外，各 channel/window/model paired comparison 均为 `24/24/0/0`；该 fit 只有 `21/24` 个成功 draw，区间按冻结的 90% reporting rule 记为 `1/0/0/1` abstain。所有可报告对照中最大 `|point shift|/paired SE=2.04`（`L=8, tmin=2, nstates=2`），低于合同里的 2.5 *诊断门*，但不能消掉另一个模型的失败/弃权；该 toy 点值结果不是实际 reference pass，也不测试多数据集覆盖率。图左画主质量 percentile interval 与注入真值，右画全部七个成对对照并以 x 标识弃权；完整每项 P/V/F/A 在 `summary.json` / `summary.csv`。

文字流程：`same snapshot bytes -> PP/A4P folds + shared covariance -> L=1/4/8 circular block draws -> same draw refit joint/PP-only/A4P-only/window/model -> fit/pair failures remain in denominator -> interval and paired-SE plot -> diagnostic-only`。专项 [`tests/test_optimize_d04_raw_reference.py`](../../tests/test_optimize_d04_raw_reference.py) **9 passed**；artifact hashes `8/8`、reader/generator/test/contract source hashes `4/4` 匹配，report 的 derived-only refresh 先验核验旧 hashes 且不重拟合；`py_compile` 与 `git diff --check` 通过。该 pilot 的 block lengths 不能认证真实 E-chain stationarity/dependence、percentile interval coverage、channel conventions 或 reviewer/source authority。仍须独立复核 fold/sign/channel 与 resampling 定义，并从获准、未封存、candidate-blind E-chain snapshot 得到 provenance/dependence/reference receipts；没有这些证据不计算 gate-ready D04 summary，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读 sealed split、不运行 GPU/QUDA。

### 2026-11-27 D04 fold、协方差与成对重抽样源码自审

对照当前合同和 `d04_raw_reference.py` 做了方法实现自审：PP 用 `0.5*(C(t)+C(16-t))`，A4P 用 `0.5*(C(t)-C(16-t))`，A4P 中点因反对称性固定为零且不进入拟合；全部 fit variants 共用由原始折叠样本构成的 `t=2..8` 联合协方差，含 25% diagonal shrinkage 与相对特征值 floor `1e-10`。每个 MBB draw 都用同一组配置索引重新计算折叠量、均值和协方差，再拟合六个 joint variants 与 PP-only/A4P-only；配对位移按 draw ordinal 对齐，任一侧拟合失败就不进入该 paired interval，失败仍留在分母。

文字流程：`raw PP/A4P rows -> even/odd fold -> shared covariance -> one ordered circular-MBB index set per draw -> 8 fits on that same draw -> paired shift or retained fit failure -> 90% valid-draw reporting threshold -> diagnostic only`。代码中 chi-square p 值仍是近似 GLS 诊断；percentile MBB 区间未做有限样本覆盖校准。自审也不能决定 exporter 的 A4P source/sink 符号、轨迹顺序是否构成平稳链、L={4,8} 是否覆盖依赖尺度或 circular wrap 是否合适。这里没有新增/重跑测试，也没有独立 reviewer；它确认代码与本地拟定合同的对应关系，不确认物理约定。

因此，本项关闭的是“明确代码实际折叠/重抽了什么”的审计缺口，不是 D04 reference gate。继续所需的最小外部包仍是获准、未封存、candidate-blind E-chain 原始 PP/A4P bytes、来源和依赖收据、production exporter/source-sink 约定，以及独立统计/物理 review。拿到前不生成 gate-ready summary、不打开 sealed split、不训练或运行 GPU；D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-27 shared NPZ 解析失败归一化与整仓复核

NPZ 共享预检器现把 ZIP 不支持的压缩方式、加密成员和损坏 DEFLATE 流产生的解码异常归一为 `ValueError`。Optimize 的 D04/D06 readers 因而沿用已有的异常处理，进入其明确的 failed/abstained 记录，而不是把格式异常作为未捕获异常漏出 task adapter。source snapshot 也按剩余聚合预算读取，最多多读 1 字节用于超限判定。流程：`captured NPZ bytes -> member/header/size preflight -> ZIP/codec parse error -> ValueError -> task-specific fail-closed denominator`；`source root -> bounded snapshot read -> same captured bytes -> reader + evidence gate`。`tests/test_source_integrity.py` **17 passed**；PR #6 修正历史报告快照测试后整仓 CPU suite **447 passed in 72.47 s**。这验证解析失败和读取预算的软件行为，不验证 reader 输入的来源或物理内容；没有读取 E/solver/operator receipts，D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不启动 GPU/QUDA。

### 2026-11-27 Optimize D04 报告补齐共享 snapshot helper 身份

跨任务 source-map audit 发现，D04 MBB generator 使用 `capture_source_snapshot`，其 raw reader 还使用共享 NPZ 预检，但当时 `_SOURCE_PATHS` 都没有绑定这两个实现。现将 `core/source_integrity.py` 与 `core/npz_safety.py` 加入 report source map，并在 README 明确它们属于生成报告所用源码。回归用例确认 source map 指向当前 tracked helpers；全仓套件覆盖此测试。

文字流程：`D04 raw reader + MBB generator + contract + test + SourceByteSnapshot + NPZ preflight helpers -> source SHA map -> report README -> artifact hashes`。审计只修正未来报告的源码依赖闭包；没有重建已有 D04 MBB 产物或改写其历史 hashes。PR #6 全仓 CPU suite **448 passed in 72.46 s**。该源码身份记录不验证 E-reference 来源、D04 拟合约定、MBB 覆盖率或 candidate-blindness；真实 D04/D06/D11 gates 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed，不运行 GPU/QUDA。

### 2026-11-27 D04 近似 chi-square GOF 的有限样本校准诊断

在已选的 `tmin=3`、PP-even/A4P-odd 联合两态 fit（13 nominal dof）上，新增 CPU 合成 pilot，检查当前 `gof_p_approx` 是否在 null 下接近均匀、检验 covariance shrinkage，并测试漏掉第三态及配置序列依赖/厚尾。共 16 个 fit cells，每格计划 300 个 fit；由于 covariance 对照复用同一批原始样本，实际为 2400 个独立生成的 configuration panels、4800 行 fit 结果，所有 fit 均留在计划分母。前 10 格包括 Ncfg=64/128 Gaussian null、Ncfg=128 同样本 covariance alpha 扫描、mild/strong omitted-state 及其 full-covariance 配对。新增 6 格比较 iid Gaussian、rho=0.30 AR(1) Gaussian、iid Student-t(ν=5)、rho=0.30 AR(1) Student-t(ν=5)；后两种 AR(1) 过程各有 estimated-covariance 与 oracle long-run covariance 配对。每个配对 panel 检查 SHA-256 相同。单配置特征仍为 27 维，注入 temporal-feature correlation `0.65`、channel correlation `0.2`、相对噪声 `0.03`；不读取生产数据。

结果摘要：

- null `Ncfg=128` 的 estimated+25%-shrinkage p 值均值/中位数为 `0.761/0.848`，`p<0.05` 为 `0/300`（Wilson 95% 上界 `0.0126`），经验 CDF 明显低于均匀参考；`Ncfg=64` 也是保守方向（均值 `0.746`，`p<0.05` 为 `2/300`）。
- 同样的 `Ncfg=128` null 样本下，known-covariance shrinkage alpha 扫描为：

  | covariance metric | mean p | median p | `p<0.05` | Wilson 95% interval |
  | --- | ---: | ---: | ---: | ---: |
  | known full, `α=0` | 0.519 | 0.507 | 12/300 = 0.040 | [0.023, 0.069] |
  | known diagonal shrinkage, `α=0.05` | 0.595 | 0.620 | 6/300 = 0.020 | [0.009, 0.043] |
  | known diagonal shrinkage, `α=0.10` | 0.656 | 0.699 | 3/300 = 0.010 | [0.003, 0.029] |
  | known diagonal shrinkage, `α=0.25` | 0.783 | 0.856 | 0/300 = 0 | [0, 0.013] |
  | known diagonal shrinkage, `α=0.50` | 0.889 | 0.947 | 0/300 = 0 | [0, 0.013] |

  同样本配对比较中，alpha 从 `0.05→0.10` 和 `0.25→0.50` 时没有一例出现更高 alpha p 值更低（`fraction_right_pvalue_lower=0`）；平均 p 位移分别为 `+0.062` 和 `+0.106`。estimated covariance 再加合同当前 `α=0.25` 时，平均 p 为 `0.761`、`p<0.05=0/300`；其保守方向与 known `α=0.25` 一致。该 DGP 下的受控结果支持“收缩 metric 会使近似 p 值更保守”这一机制解释，但不同 alpha 未作多重性校正，不能据此挑选一个校准阈值或生产 alpha；拟合有限样本及 covariance estimation 仍可能共同作用。
- strong 三态遗漏的 estimated+shrinkage fit 只有 `2/300=0.0067` 达到 `p<0.05`（CI `[0.0018,0.0240]`）；对同一批 300 个样本用 known full covariance 后为 `24/300=0.080`（CI `[0.054,0.116]`），每个有效 panel 的 oracle p 值都低于对应 estimated+shrinkage p 值，平均差（oracle−estimated）`−0.241`。这表明本合成设定下 power 对协方差度量敏感；alternative 是探索性强压力格，不是预注册确认检验。
- 配置序列相关/厚尾压力格显示，按 iid 规则用 `sample covariance / Ncfg` 会在正相关下严重低估均值方差。`Ncfg=128, rho=0.30` 的精确 AR(1) 有限样本膨胀因子为 `1.8476`。p 值均值和 `p<0.05` 拒绝率为：iid Gaussian estimated covariance `0.738 / 0/300`；AR(1) Gaussian estimated `0.314 / 65/300=0.217`；iid Student-t(5) estimated `0.769 / 0/300`；AR(1) t(5) estimated `0.323 / 49/300=0.163`。因此相同的 shrinkage 方案可从 iid 的保守行为变成有明显过拒绝的行为，具体取决于链相关。
- 同一 AR(1) 样本改用已知精确 long-run covariance（`Var(mean)=Σ/Ncfg × 1.8476`）后，Gaussian 的 `p<0.05` 为 `19/300=0.063`（Wilson 95% CI `[0.041,0.097]`），Student-t(5) 为 `20/300=0.067`（CI `[0.044,0.101]`）。两者比 estimated-iid-covariance 的 `21.7%/16.3%` 接近标称 5%，但不是生产估计方法；1%尾部仍粗，其中 AR(1) t(5) oracle 有 `7/300=2.3%` 达到 `p<0.01`。这组配对证据支持“需要 dependence-aware mean covariance/误差”的方法方向，却不能认证当前 bounded block-risk receipt、Markov gap/TV 或任何真实 HMC chain。

图文报告：[D04 GOF 校准图与完整分母/配对摘要](d04_gof_calibration_cpu_20261127_v1/README.md)。第一张图含 covariance-alpha null ECDF、strong-alternative 同样本配对散点和前十格拒绝率；第二张图单列六个 iid/AR(1)/Student-t stress cells 的 p-value ECDF 与 Wilson 拒绝区间。流程为：`固定 generator / seeds -> 2400 个 raw panel samples -> covariance / AR(1) / Student-t paired panels -> PP-even/A4P-odd + 三组确定性 multistart 两态 fit -> 13-dof approximate chi-square p -> 完整 4800-fit 分母 / ECDF / Wilson / paired contrasts -> diagnostic-only`。本报告完整记录 per-cell seed map 与 4800 行 panel-fit 结果；artifact hashes `13/13` 与 6 个 source snapshot hashes `6/6` 一致。

解释边界：每个阈值在 `n=300` 下的 MCSE 是 `0.00574`（1%）和 `0.01258`（5%），因此 1% 尾部尤其粗；DKW 带是单格描述参考，图上多格比较不是多重性控制。已知 stationary covariance 与 exact finite-N long-run covariance 是 generator oracle，不是可部署估计器；只有一个 `rho=0.30`、一个 ν=5、一个 Gaussian feature covariance 和当前 optimizer/fit 流程，未覆盖真实 HMC chain、非平稳/多时间尺度依赖、其他 tail weight、窗口/态数选择或真实 exporter 约定。不能将相同 panels 用于调整阈值后再宣称独立通过。

下一步对更宽的 rho/ν 网格做独立预冻结 null calibration，并为 covariance-of-mean 与 block/HAC 估计建立独立训练/校准/验证 panel；比较 approximate chi-square 和每个 parametric-bootstrap panel 都重估 covariance/spectrum 的 p 值，预先冻结窗口/模型选择处理、校准误差与尾部区间，并保留完整失败分母。由独立统计审阅者复核 fold/sign、long-run covariance 与 nominal dof。合成压力结果不能替代获准、candidate-blind E-chain snapshot、来源/依赖 receipts 和独立 review；在这些输入到位前维持 D04 `NOT_READY/UNCERTIFIED`、`physical_score=null`，不读取 sealed split、不启动 GPU/QUDA。

### 2026-11-27 D04 iid Gaussian nested parametric-bootstrap pilot

为具体推进上一节提出的校准候选，新增独立脚本 [`d04_parametric_bootstrap_diagnostic.py`](d04_parametric_bootstrap_diagnostic.py) 与[图文报告](d04_parametric_bootstrap_cpu_20261127_v1/README.md)。预先固定 60 个外层 iid Gaussian 两态 null panels、每 panel `Ncfg=128` 和 199 个内层 parametric replicates。先按当前 D04 `tmin=3` 联合 fit 拟合两态质量，再在固定质量下用同一 GLS covariance 解振幅以重建完整 27 维 fitted null mean；外层原始 panel 的未收缩 covariance 用作 plug-in generator，最小特征值 floor 为最大 eigenvalue 的 `1e-12`。每个内层 panel 重新做 PP-even/A4P-odd folding、估计 covariance、25% diagonal shrinkage、eigenvalue floor 与三起点谱拟合。当前 runner 的保守上尾 p 值为 `(1 + #{成功 draws 中 χ²_boot >= χ²_observed} + 失败 refits)/(planned draws + 1)`；至少 180/199 个 refit 成功才报告，否则该 panel abstain。原 v1 报告的 11,940 次内层 refit 全部成功，因此本次失败计为超越的修正不改变该历史报告的数值。

所有外层结果和内层 refit 均有效：approximate-chi-square outer denominator `60/60/0/0`，bootstrap outer p-value denominator `60/60/0/0`，bootstrap draw denominator `11940/11940/0/0`（均为 P/V/F/A）。当前这 60 个 outer panels 下，approximate chi-square p 值均值/中位数为 `0.752/0.839`，KS distance-to-uniform 为 `0.419`，`p<0.05` 是 `1/60=0.0167`（Wilson 95% CI `[0.003,0.089]`）；parametric-bootstrap p 值均值/中位数为 `0.485/0.530`，KS distance 为 `0.065`，`p<0.05` 是 `3/60=0.050`（Wilson 95% CI `[0.017,0.137]`）。在相同 60 个 outer panels 上，bootstrap p 值每例均低于 approximate chi-square p 值，平均配对差（bootstrap−approximate）`−0.268`。图左显示 bootstrap ECDF 接近 uniform reference、而 approximate chi-square curve 偏向大 p 值；图右给出 1%/5% size 与 Wilson 区间。[图表](d04_parametric_bootstrap_cpu_20261127_v1/bootstrap_calibration.png)

解读边界：外层 `n=60` 的拒绝率 MCSE 为 `0.0128`（1%）和 `0.0281`（5%）；内层 `B=199` 的 p-value 网格步长为 `0.005`，还存在嵌套模拟噪声。5% bootstrap 拒绝率的区间很宽，因此本结果只是证明“重拟合 covariance 与 spectrum 的 plug-in bootstrap 候选”值得继续校准，不是有限样本 size/coverage 认证。当前 pilot 仅 iid Gaussian；plug-in raw covariance、拟合均值重建和 multistart 规则均需独立审阅，AR(1)/厚尾/拟合选择尚未进入 bootstrap。此报告的 14/14 artifact hashes 与 7/7 source snapshot hashes 匹配；`physical_score=null`，D04 reference gate 仍 abstained。

下一步以更大的独立外层 panel set 比较 approximate chi-square 与 parametric bootstrap，并把 bootstrap 纳入先前的 rho/ν stress grid；冻结 independent calibration 与 untouched validation split，预先登记 p-value 失败分母及多重性处理，再由独立统计/物理 reviewer 检查拟合均值 reconstruction 和 covariance plug-in 方案。没有获准、candidate-blind E-chain 与来源/依赖收据时继续保持 `NOT_READY/UNCERTIFIED`，不将 synthetic bootstrap 写成物理 reference、不打开 sealed split、不启动 GPU/QUDA。

### 2026-11-27 D04 AR(1) null 下的依赖感知 bootstrap 复核

为检验上一节 iid parametric bootstrap 是否能面对已知配置序列相关，新增 [`d04_ar1_bootstrap_diagnostic.py`](d04_ar1_bootstrap_diagnostic.py) 和[完整图文报告](d04_ar1_bootstrap_cpu_20261127_v1/README.md)。冻结 `Ncfg=128`、外层 `160` 个独立 stationary Gaussian AR(1) 两态 null panels、真值 `rho=0.30`、每外层 panel/每 bootstrap 方法 `B=199`；相同 panel 配对比较当前 approximate chi-square、iid plug-in bootstrap、以及按该 panel 的 27 个原始 feature series pooled lag-1 OLS 估计 rho 的 AR(1) plug-in bootstrap。两 bootstrap 方法使用同一外层 fit 得到的 fitted null mean 与未收缩样本协方差；每个内层 replicate 都重做 fold、25% diagonal covariance shrinkage、特征值 floor 与三起点两态谱 fit。`Var(mean)` 对 iid 估计的精确 AR(1) 膨胀因子为 `1.8475765`。

结果分母全部闭合且无失败/abstention：outer fit `160/160/0/0`；rho estimate `160/160/0/0`；两 bootstrap outer p-value 各 `160/160/0/0`；每臂内层 draw 各 `31840/31840/0/0`（P/V/F/A）。SHA-256 样本 hash 有 160 个唯一值；报告 artifact hashes `13/13`、source snapshot hashes `6/6` 全部匹配。旧 v1 结果中的 31,840 个 draws/arm 全部成功，因此新加的失败最不利计数规则不改其 p 值或拒绝率。5% rejection 的配对结果是：

| p-value method | rejection | Wilson 95% CI | empirical p-value KS distance | mean p |
| --- | ---: | ---: | ---: | ---: |
| approximate chi-square | `32/160 = 20.0%` | `[14.5%, 26.9%]` | `0.246` | `0.349` |
| iid parametric bootstrap | `72/160 = 45.0%` | `[37.5%, 52.7%]` | `0.564` | `0.146` |
| estimated-AR(1) parametric bootstrap | `10/160 = 6.25%` | `[3.4%, 11.1%]` | `0.093` | `0.463` |

在 1% threshold，三者 rejection 分别是 `11/160=6.88%`、`33/160=20.63%`、`2/160=1.25%`；AR(1) bootstrap Wilson 95% CI 为 `[0.34%,4.44%]`，但尾部区间仍很宽。rho-hat 均值/中位数是 `0.286/0.288`，均值 bias `−0.014`，标准差 `0.041`，5–95% 分位 `[0.225,0.351]`。图文诊断把三种 p-value 的经验 CDF、1%/5% Wilson 区间以及 rho recovery histogram 并列展示：[AR(1) bootstrap 图](d04_ar1_bootstrap_cpu_20261127_v1/ar1_bootstrap_calibration.png)。文字流程：`独立 AR(1) null panel -> paired outer fit -> iid / pooled-rho AR(1) parametric draws -> 每 draw 重估 covariance 并重 fit -> p-value / failure denominator / Wilson + ECDF -> synthetic-only report`。

**诊断结论：**该单一 Gaussian `rho=0.30` 合成机制下，朴素 iid bootstrap 破坏了原始序列相关，误拒率比 approximate chi-square 更高；估计 rho 的 AR(1) bootstrap 把 5% rejection 从 `45%` 降到 `6.25%`，其 Wilson 区间包含标称 5%，且 p-value KS distance 从 `0.564` 降至 `0.093`。这是对依赖感知校准方向的支持，不是校准认证：外层仅 160 例，5% MCSE 为 `0.0172`；1% 更粗；rho、创新分布、特征协方差、stationarity、fit window 都只有一个设定。 pooled rho、plug-in raw covariance 与 fitted-mean reconstruction 尚未独立 review，图中的单方法 DKW 带也不作跨方法多重性校正。报告运行约 35 分钟，后续多格 refit 应按预冻结 cell 分批并提供运行进度，不能在看过结果后减少/改动分母。

**接手的下一步：**先由独立审阅者逐式检查 pooled lag-1 OLS 的适用假设、AR(1) bootstrap 的 stationary initialization、raw marginal covariance plug-in、fitted mean reconstruction 和 p-value ties/失败口径；审阅结论须附一页文字流程或图并逐项指向源码。之后预注册一个小而有判别力的 held-out 网格（至少 `rho={0.0,0.3,0.6}`，另含厚尾/创新分布 stress），同 panel 配对比较 approximate、iid bootstrap、estimated-AR(1)、circular-block/HAC bootstrap；校准/方法选择 panels 与 untouched validation panels 必须用不同 seed manifest。先用较小 screening cell 估算每 cell 成本，再冻结确认性样本数和 1%/5% MC 误差目标；所有失败、abstain 和 MC 区间完整保留。若 AR(1) 在非 AR(1) 或多尺度压力下偏离，报告适用边界，优先比较 block/HAC 而不是增加 rho 调参。没有授权的 candidate-blind E-chain bytes、来源/依赖 receipts、production source/sink convention 和独立统计/物理 review 前，不生成 gate-ready D04 reference，不读 sealed split、不运行 GPU/QUDA，继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-27 D04 bootstrap 失败值的保守上尾计入

复核上面 iid/AR(1) nested-bootstrap 实现后发现：旧公式把 p 值分母设为 `valid+1`，只要成功 refit 达到 `90%` 门槛就丢开其余失败值；虽然失败数在完整分母另有记录，但这会条件化在“拟合成功”，且不能声称是 planned-draw 下的完整上尾估计。现将共用 helper `_bootstrap_upper_tail_pvalue` 接入 iid 与 estimated-AR(1) 两条路径：有效拟合中 `chi2_boot >= chi2_observed` 的次数照常计，失败 refit 按最不利的上尾超越计，分母固定为 `planned+1`；若成功数低于冻结的 `90%`，panel 整体 abstain。形式为 `(1 + valid_exceedances + failed_refits)/(planned_draws+1)`，它对未知失败统计量给出上尾保守 completion；这不是额外 Monte Carlo 样本，也不把 failure 伪装成观测值。

图文流程：`每 panel 预定 B 次 inner refit -> 分成 valid / failed 并闭合 planned denominator -> 若 valid < 0.90B 则 ABSTAIN -> 否则把每个 failed refit 当作 exceedance -> 以 B+1 固定分母算保守上尾 p -> 外层校准仅汇总可报告 panel`。回归测试覆盖无失败时与标准 rank formula 一致、失败增加上尾 p、有效数不足弃权、分母不闭合时报错；`tests/test_optimize_d04_bootstrap_pvalue.py` **4 passed**，两个 runner `py_compile` 通过。历史 iid 与 AR(1) v1 报告的所有内层拟合都成功，故旧点值/拒绝率维持不变；历史 artifact hashes/source snapshots仍是其原始实现快照，不重写、不重复运行旧的 35 分钟 AR(1) 网格。此次只修复小样本失败分母策略，未解决 rho 估计误差、厚尾/多时间尺度依赖、finite-sample GOF 校准、模型选择或生产 E-reference；这些仍需独立审查和新 frozen held-out panel。保持两项 D06 对比、bounded block-risk estimand 与 `NOT_READY/UNCERTIFIED`，不读 sealed split、不启动 GPU/QUDA。

### 2026-11-28 Optimize no-launch source closure 自审

按不新增 D04 synthetic seed/rho/block-length 扫描的边界，只对 `draft_plan.py` 的 no-launch source map 做本地 import 闭包与摘要核对。21 个已声明源码/合同文件都存在，AST 遍历其本地 import 边后仍是 21 个，无未列出的本地 Python 依赖；`build_plan()` 生成的每个 source digest 与当下文件字节 `21/21` 匹配。该清单覆盖 D04 raw reader、D06 snapshot/Markov reducer、D11 metadata adapter、trainable-W 原型以及共享 evidence/source/NPZ helpers；它证明的是计划文件的源码身份，不是生产 evaluator 的运行依赖、输入来源或物理结果。

文字流程：`no-launch _source_paths -> 捕获 21 个源码/合同路径 -> AST 递归本地 import closure -> 与 source_hashes 逐字节核对 -> 无缺项 -> launch_allowed=false`。此次没有写入新结果目录、读 measurement/calibration/sealed bytes、重跑 synthetic panels 或启动 GPU/QUDA。当前物理认证门仍 `5/0/0/5`，数据输入 `0/0/0/0`，`NOT_READY/UNCERTIFIED`、`physical_score=null` 不变。下一软件工作应等待获准 development/calibration package 后，让 reviewed production evaluator 从同一 immutable snapshot 派生 D04/D11 summaries 和三臂 paired receipts；不得把 source closure 解释成 reference/effect/cost/coverage pass。

### 2026-11-27 D04 bootstrap 源码假设审计与校准精度门槛

本轮逐段检查了 [`d04_ar1_bootstrap_diagnostic.py`](d04_ar1_bootstrap_diagnostic.py) 的 `_sample_stationary_ar1`、`_estimate_common_rho` 与 outer/inner 调用链，以及 [`d04_parametric_bootstrap_diagnostic.py`](d04_parametric_bootstrap_diagnostic.py) 的拟合均值重建、raw covariance plug-in 和失败值计数；并与 [`d04_raw_reference.py`](d04_raw_reference.py) 的 covariance-of-mean、GLS objective、nominal degrees of freedom 对照。此项是实现作者对当前源码的自审，不是独立统计审查，也没有新读入数据或运行模拟。

**核实的实现性质与适用边界：**

- `_sample_stationary_ar1` 先取 `z_0 ~ N(0, Σ)`，随后按 `z_t = ρ z_(t-1) + sqrt(1-ρ²) ε_t`、`ε_t ~ N(0, Σ)` 递推，最后加上拟合均值。对 `|ρ|<1`、共同 scalar rho、Gaussian innovation 和 stationary marginal covariance `Σ`，该构造的有限段每个时点 marginal covariance 正确；它没有表示多个相关时间尺度、feature-specific rho、非平稳链、热化漂移或厚尾创新。
- `_estimate_common_rho` 把 27 个 feature 各自减 panel sample mean 后，汇总相邻乘积与平方和得到一个 pooled lag-1 OLS rho，并截断到 `[-0.95, 0.95]`。在“所有 feature 共用 rho”的 DGP 下，历史面板显示轻微向下偏差；对不同分量有不同相关时间、负/长记忆结构或短链热化效应时，它只是一个加权摘要，不能当作逐分量 Markov 参数。估计误差也没有在单个 outer panel 的 inner draw 中重新抽取；这是 plug-in bootstrap 的条件近似，需由独立 calibration 决定是否足够。
- 可在获准 calibration bytes 上与 pooled OLS 比较一个 stationary matrix-normal profile-likelihood 候选，而非把任何候选预先宣布为优胜者。令 `X∈R^(N×27)`、`R_ij(ρ)=ρ^|i-j|`、`X~MN(1 μᵀ,R(ρ),Σ)`；对每个 `ρ∈[-0.95,0.95]`，先算 `μ_hat(ρ)=(1ᵀR⁻¹1)⁻¹1ᵀR⁻¹X`、`S(ρ)=(X-1μ_hatᵀ)ᵀR⁻¹(X-1μ_hatᵀ)`，再最小化 profile deviance `27 log|R(ρ)| + N log|S(ρ)/N|`。这会同时 profile mean 与未知 feature covariance，避免把 arithmetic-centering OLS 当有限样本无偏；仍假定平稳共同-rho Gaussian、Σ full-rank，不能代表 feature-specific/多尺度/非高斯链。实现可用 Cholesky，或 AR(1) 精确三对角 precision 与解析 `log|R|`，并对 profile feature covariance 求 `logdet`；不得悄悄加 ridge。若 `S` 不可识别、profile 区间触碰 `±0.95` 或 ACF/innovation 检查不符 AR(1)，该 panel 应 abstain/转入 block-HAC lane，而非使用被截断的 rho 点值。比较图应并列 OLS 与 profile-likelihood rho、profile 曲线/区间、逐 feature lag-1 残差及覆盖率；是否采用由独立 held-out calibration 决定。
- `_regularize_sample_covariance` 使用 outer panel 的原始 configuration covariance（`ddof=1`）和极小正定 floor 生成 bootstrap configurations；每个内层样本再由 reader 重算 `cov(sample)/Ncfg`、25% diagonal shrinkage 和 `1e-10` relative eigenvalue floor。该顺序实现上前后一致，但依赖 raw sample covariance 与共同 AR(1) 模型能代表真实 marginal/long-run covariance；不能把 shrinkage covariance-of-mean 误当 long-run covariance。
- `_fitted_null_mean` 从主窗 `t=3..8` 的选中列及同一拟合协方差出发，在拟合 masses 固定时解 GLS amplitudes，再按 feature descriptors 重建 27 项 null mean；列标签顺序有显式一致性检查。`_fit_variant` 的三组 deterministic starts、质量坐标界、目标函数与 `dof = nobs - fitted_parameter_count` 在源码上闭合，当前主拟合 nominal dof 为 13。近边界、多态未识别、按结果选择 window/model，以及 covariance 估计与拟合残差的有限样本相关，仍会破坏把 `chi2.sf(..., 13)` 当校准 p-value 的条件。
- 当前共享 p-value helper 用 `1 + valid_exceedances + failed_refits` 除以 `planned_draws + 1`；`chi2_boot >= chi2_observed` 将 ties 放入上尾，失败 refit 作为最不利上尾 exceedance，低于 90% 成功拟合则 abstain。源码逻辑闭合了 planned denominator；历史 AR(1) v1 每个方法 `31,840/31,840` 内层拟合成功，所以后来的失败计数修复不改该报告点值，但旧 artifact 的 source snapshot 仍忠实记录当时版本。

**历史数据对“校准”的实际支持：**[`AR(1) v1 报告`](d04_ar1_bootstrap_cpu_20261127_v1/README.md)只有 `160` 个 outer panels、每方法 `B=199`。estimated-AR(1) bootstrap 在 1% 阈值拒绝 `2/160=1.25%`，Wilson 95% CI 为 `[0.34%, 4.44%]`；5% 拒绝 `10/160=6.25%`，区间 `[3.43%, 11.12%]`。同批 pooled rho 均值 `0.28623`，真值 `0.30`，偏差 `-0.01377`、标准差 `0.04079`。所以结果显示它比 iid plug-in bootstrap 在这个单一平稳 Gaussian toy 下少过拒绝，但样本量不足以判断 1%/5% calibration；不能把“区间包含标称值”写成已校准。`B=199` 的 rank p-value 最小步长为 `1/200=0.005`，对合同 `p>=0.01` 门槛过于粗。

**获准独立 calibration package 到位后的精度规则（规划值，不授权或触发本轮新合成扫描）：**

- 对单个 panel 的 bootstrap exceedance probability，在 `p≈0.01` 附近要求 pointwise 95% 正态近似 MC half-width 不大于 `0.002`（标称 1% 的 20%）；公式 `B ≈ z_(0.975)^2 p(1-p)/0.002^2` 给出约 `9,508` draws。最终区间改用 exact binomial interval；该数是内层模拟精度规划，不是物理数据量或通过证据。
- 外层校准若预注册 `K=6` 个 null strata、同时查看 `α={0.01,0.05}` 共 12 个 rejection rates，并要求 familywise 95% MC half-width ≤ `0.002`，Bonferroni 正态规划 `N ≈ z_(1-0.05/(2×12))^2 × 0.01×0.99 / 0.002^2` 得每 strata 约 `20,320` 个独立 panel。若实际 strata 数不同，必须按实际 `K` 重算；最终报告 Wilson/Clopper–Pearson 区间和完整计划分母。这个预算明显高于 v1，故应先评估实际 fit 成本，并使用预注册的 sequential Monte Carlo confidence sequence：每 panel 先做 199 draws，再按固定批量追加；只有 99% anytime-valid interval 已完全落在 `0.01` 与 `0.05` 同侧时才提前停，达到 9,999 draws 仍跨门槛则记为 MC-indeterminate/abstain。外层固定独立 panel ID；若要提前停止，另用对 12 个 family outcomes 作 alpha-spending 的 simultaneous confidence sequence。不可用重复查看普通 95% CI 的方式偷看停止。
- 这些数只为未来经授权、独立于方法开发集的 calibration 输入规划计算预算。当前冻结状态仍禁止重跑同一 synthetic generator 的 seed/rho/block 扫描；没有获准 bytes、来源 manifest 和 independent review 时，不创建 panel、不用合成数字补门槛，D04 继续 `NOT_READY/UNCERTIFIED`。

**图文交付和后续 agent handoff：**

```text
获准且与开发集独立的 calibration bytes + provenance/hash
  -> 固定 feature order、链 ID 与预注册 null strata
  -> outer fit (tmin=3, nstates=2) / rho_hat / raw covariance
  -> inner bootstrap: B=199 -> anytime-valid MC interval -> 批量扩到最多 9,999
       ├─ valid < 90% planned: ABSTAIN
       ├─ MC interval 跨 0.01 或 0.05: 追加或记 MC_INDETERMINATE
       └─ 不跨阈值: 保存 p-value、rho、协方差、所有失败与 denominator
  -> 独立 held-out strata 的 rejection rate + 同时 exact CI
  -> 仅当 reviewer 接受校准误差和拟合约定后，才考虑关闭 D04 GOF 子门
```

下一位执行 agent 必须先获得 package 的显式来源/使用授权，并由未参与该实现的人复核 pooled rho、profile-likelihood 推导、协方差估计与拟合窗/符号约定；再从同一 immutable snapshot 生成三张图：① `p`-value ECDF 对 Uniform(0,1)，展示同时置信带；② `α=1%/5%` 的拒绝率点与精确区间，标 nominal line、分母及失败/abstain；③ pooled-OLS/profile-likelihood rho 对已知/可审参考 rho 的恢复图，并展示 profile 曲线、逐 feature lag-1 residual 和 strata。图下同时给出文本 denominator 流程和 CPU/precision/cost。此自审只关闭“源码假设尚未逐项核对”的文档缺口，不关闭独立审阅、D04 reference、production convention 或统计校准门；不读 sealed data，不启动 GPU/QUDA，`physical_score=null` 不变。

### 2026-11-27 D04 stationary matrix-normal rho 候选的纯软件实现

为把上一节公式从纸面推进到可审查代码，在 [`d04_ar1_bootstrap_diagnostic.py`](d04_ar1_bootstrap_diagnostic.py) 新增 `_profile_matrix_normal_deviance` 与 `_profile_common_rho_candidate`。给定已有的 `N×d` feature panel 和候选 rho，前者应用 stationary AR(1) 精确三对角 precision、profile GLS feature mean，再以 residual scatter 的 `S/N` profile full feature covariance；row covariance 用解析 `log|R|=(N-1)log(1-rho²)`，feature covariance 用 `slogdet`，目标为 `d log|R| + N log|S/N|`（省略与 rho 无关常数）。后者在 `[-0.95,0.95]` 评估固定 81 点网格，精化每个网格已分辨的局部极小并比较两端点，返回 candidate、完整 profile grid/deviance、局部精化数和 `boundary_hit`。该过程降低单次 evaluation 的矩阵成本并减少单起点局部陷阱，但有限网格不构成任意窄极小的数学全局证明；profiled covariance 不正定、输入非有限或优化失败时 fail closed。

文字流程：`固定 N×d panel -> 精确 AR(1) 三对角 precision + row logdet -> GLS profile mean -> profile full feature covariance -> 81 点 profile 曲线 -> 精化已分辨局部极小 + endpoint check -> 保存 profile/boundary/failure`。新增 [`test_optimize_d04_ar1_profile_rho.py`](../../tests/test_optimize_d04_ar1_profile_rho.py) 用确定性代数 fixture 核对正/负 rho 的直接矩阵公式、feature 平移/缩放重参数下 rho 候选不变、奇异 profile covariance 被拒绝；与 p-value 分母回归合跑 `python -m pytest -q tests/test_optimize_d04_ar1_profile_rho.py tests/test_optimize_d04_bootstrap_pvalue.py` 为 **8 passed**，`git diff --check` 通过。

这只实现了一个待校准 estimator 候选：81 点 profile 加局部精化不能排除网格间任意窄的极小；未给 rho interval、未接入现有 AR(1) runner、未改变冻结 p-value 路径，也没有对报告 panel、随机 seed 或新 synthetic generator 运行它。最新代码上的 `python -m pytest -q tests/test_optimize*.py tests/test_wilson*.py` 为 **372 passed in 75.75 s**；这是 Optimize/Wilson 定向 CPU 回归，不是完整仓库测试或物理校准。下一步须在获准独立 calibration bytes 上检查整条 profile 曲线/多峰与边界、同 pooled OLS 对照 rho 恢复和 tail calibration，并画 rho/feature residual 诊断；独立统计审阅同意之前，现行估计器保持不变，D04 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-28 Optimize/shared evidence 的超范围有限数 fail-closed 补齐

复核 D06 Markov envelope 路径发现，`evidence_adapter._finite` 与共享 `core.evidence._finite` 接受 `numbers.Real` 后直接做 `float(value)`；合法 Python `int` 但超出 double 范围时会抛 `OverflowError`，打断 adapter，而非返回 schema error/abstain。现让两个 validator 把转换越界、类型转换异常统一转成普通有限数校验失败。对已构造 envelope 再注入 `gamma_ps_lower=10**400` 的负控现在按既有 D06 失败路径 abstain，不提升阶段、不吞掉样本；Wilson q-reader 同轮的数值溢出负控见 [`tasks/wilson_loop/todo.md`](../wilson_loop/todo.md)。

文字流程：`D06 envelope gamma -> shared evidence finite-real validation -> task adapter finite-real validation -> gamma 不在 (0,1] -> statistical stage abstained`；超 double 范围整数不再越界抛错。定向测试 **43 passed**；随后当前 PR #6 worktree 的完整 `python -m pytest -q tests` **464 passed in 76.45 s**，`git diff --check` 通过。这里只关闭 metadata 数值异常逃逸；不改变 D04 reference、D06 estimand/Markov 假设、SLSQP/degree-4 对照或 D11 谱算符结论，也不产生 chain gap、TV、reference、solver-cost 或 SU(3) receipt。未访问 sealed bytes、未新增 synthetic panel/GPU 运行；三个 Optimize gate 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-28 D04 独立合成依赖压力筛查（小样本，只用于方法分流）

新增 [`d04_heldout_dependence_diagnostic.py`](d04_heldout_dependence_diagnostic.py) 与 [筛查报告/图表](d04_dependence_screening_cpu_20261128_v1/README.md)，在预先冻结的五个合成 null strata 上配对比较现行 13-dof approximate chi-square、iid plug-in parametric bootstrap、pooled-OLS estimated-AR(1) bootstrap 和 `L=8` circular moving-block bootstrap；另记录 pooled OLS 与 matrix-normal profile rho 的恢复。strata 为 iid Gaussian、Gaussian AR(1) `rho=0.30/0.60`、`t(5)` innovation AR(1) `rho=0.30`，以及 `rho_fast=0.15/rho_slow=0.75`、fast weight 0.65 的两尺度 Gaussian mixture。流程：`冻结 DGP/fit/方法与 disjoint seed streams -> 每格生成 12 个 Ncfg=128 有序面板 -> 每面板作共同 PP-even/A4P-odd 两态 tmin=3 fit -> approximate / 三种 bootstrap -> failures 计入计划分母或触发 abstain -> 画 ECDF、1%/5% Wilson 区间、rho recovery -> synthetic screening only`。

筛查总计 60 个 outer panels；每种 bootstrap 计划 2,340 个 inner refits。各方法 inner fit 均为 `2340/2340/0/0`（planned/valid/failed/abstained）。当前 seed 下 5% 拒绝计数（每 stratum 12 个 outer panels）为：iid Gaussian 四法均 `0/12`；Gaussian AR(1) `rho=0.30` 的 approximate/iid/estimated-AR(1)/block 分别 `4/12, 6/12, 1/12, 1/12`；`rho=0.60` 分别 `10/12, 11/12, 1/12, 1/12`；`t(5)` AR(1) stress 中仅 iid bootstrap 为 `5/12`，其余为 `0/12`；两尺度 mixture 为 `6/12, 8/12, 4/12, 3/12`。这些计数的 Wilson 区间很宽，是描述性筛查，不能据此宣布任一方法通过校准。inner `B=39` 的最小可报告 rank p-value 为 `1/40=0.025`，因此 1% rejection 结构性为零，完全不能作为 1% size evidence。

报告保存 panel CSV、seed manifest、source snapshots、三张图与 hashes；18/18 artifacts、10/10 source snapshots 已核对。独立粗略计时为 20 次 nonlinear refit 用时 0.7295 s（约 0.0365 s/refit）。原拟议的 `200 outer × 199 inner × 5 strata × 3 bootstrap methods` 约需 597,000 次 inner nonlinear refit，粗略单线程估计约 6.1 小时，尚未计入 outer fit/profile 与绘图成本。因此先保留本小规模分流筛查，不把昂贵的 full grid 伪装成已完成；如将来决定运行确认设计，应先明确所需外层 MC 精度/多重性和算力预算，并在独立审阅后冻结分母。注意这张已冻结的筛查 ECDF 图使用逐曲线 pointwise 95% DKW band，并非跨 20 条曲线的同时带；当前 runner 已改成未来报告使用 Bonferroni simultaneous DKW band。拒绝率图显示逐格 Wilson 95% 区间，没有多重性校正。

此项仅检查已声明 Gaussian/AR(1)/厚尾/多尺度合成机制对四种校准候选的方向性影响；profile-rho 只作 nuisance recovery 诊断，bootstrap 仍使用冻结 pooled OLS 估计值。它不验证真实 Markov chain 的 stationarity、HMC dependence、production source/sink、E-chain provenance、D04 reference、coverage 或 candidate blindness。未读取 sealed bytes、未启动 GPU/QUDA，`physical_score=null`；D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`。下一步先由独立统计审阅者复核 DGP、bootstrap fitted-mean/covariance plug-in、失败计数和图示，再决定是否值得按预注册 MC 目标扩大纯合成 panel；真实 D04 gate 仍需获准 candidate-blind E-chain package、来源/依赖 receipts、production convention 与独立物理 review。

### 2026-11-28 D04 calibration helpers 的作者自审（不是独立统计 review）

为在等待独立审阅与授权 package 时继续推进，逐式核对当前 `d04_ar1_bootstrap_diagnostic.py`、`d04_parametric_bootstrap_diagnostic.py`、`d04_heldout_dependence_diagnostic.py` 与其失败计数测试。**这是实现者自审，不满足此前要求的 independent reviewer。**未读取报告以外的 E-chain/solver/operator bytes，也没有再抽 synthetic panel 或改变冻结 DGP。

公式与软件路径复核如下：

1. `_sample_stationary_ar1` 先抽 `z_0~N(0,Σ)`，随后按 `z_t=ρ z_(t-1)+sqrt(1-ρ²) ε_t`、`ε_t~N(0,Σ)` 递推，故每步 stationary marginal covariance 都是 `Σ`，滞后协方差为 `ρ^k Σ`。`_finite_n_mean_variance_factor` 的 `1+2 Σ_(k=1)^(N-1)(1-k/N)ρ_k` 是有限长度样本均值方差对 iid `Σ/N` 的精确比值；多尺度生成器将独立 fast/slow AR 残差按平方根权重相加，故线性相关函数为权重平均。这里假设 stationarity 与生成器给定的相关核，不能证明实测链满足它。
2. `_estimate_common_rho` 对所有 feature 的去均值 lag-1 乘积与 lag-0 平方求一个 pooled 比值，再 clip 到 `[-0.95,0.95]`。它估计的是“各 feature 共享同一 scalar AR(1)”下的 nuisance 候选；有限样本偏差、特征异质 rho、慢快混合、厚尾与平衡性均未由公式消失。现有 bootstrap 将 `rho_hat` 和原面板 sample covariance 代入 stationary Gaussian generator，内层 refit 虽重估谱 fit，却不重估/传播 rho 与 generator covariance 的估计误差，因此是 plug-in 条件程序，不自动具有名义 size。
3. `_profile_matrix_normal_deviance` 实作 separable matrix-normal 工作模型 `Y~MN(1 μᵀ,R_ρ,Σ)`：用 stationary AR(1) 精确三对角 `R_ρ⁻¹` 求 GLS `μ_hat`，以 `S/N` profile feature covariance，再比较 `d log|R_ρ| + N log|S/N|`，其中 `log|R_ρ|=(N−1)log(1−ρ²)`。目标只省略与 rho 无关常数，不是已校准 likelihood-ratio statistic。profile helper 的 81 点网格 + 已分辨局部极小精化不是全局最优证明；`boundary_hit` 应使调用方 abstain。该 likelihood 仍只适用于共同 rho、stationary Gaussian、separable row/feature covariance 假设。
4. `_circular_moving_block_sample` 对每个完整 feature vector 去样本均值，按预定 `L=8` 循环抽连续 residual chunks，并加回 fitted null mean；它保留 chunk 内时间邻接和 feature vector 联合结构，但 wraparound 会把首尾接成邻居，且单一固定 L 不能覆盖未知链相关尺度。旧报告上的 L/B 敏感度并没有验证物理链 dependence。
5. `_bootstrap_upper_tail_pvalue` 将 tie (`chi2_boot >= chi2_obs`) 放入上尾，失败 refit 作为最不利 exceedance，用 `B+1` 分母；有效拟合不足 `ceil(0.90B)` 则 abstain。这对缺失统计量给出保守上尾计数，但不修正 plug-in generator 失配，也不等价于外层 type-I error 已校准。当前 `B=39` 筛查的最小非零 bootstrap rank p 为 `1/40=0.025`，1% tail 不可识别。

文字流程：`独立 outer panel -> fold/共同 tmin=3 两态 fit -> pooled OLS rho 与 profile rho 只作 nuisance recovery -> 用同一 fitted mean / sample covariance 生成 iid、plug-in AR(1) 或 L=8 MBB panel -> 每个 draw 重跑 fit -> tie 计上尾、失败计 conservative exceedance、有效率<90% 即 abstain -> 12 panel/stratum 的拒绝率只作分流`。检查结论与既有观察一致：estimated-AR(1) bootstrap 在某些 Gaussian AR(1) 格优于 iid/approximate，厚尾与多尺度格表现不同；该方向性结果不足以选定通用方法。全仓 suite **482 passed**（含本轮 Wilson 新增回归）；该 suite 证明实现和 fail-closed contract 行为，不证明这些渐近/plug-in假设或独立校准。

**尚缺项和交接：**由未参与该实现的统计 reviewer 复核 pooled rho finite-sample 行为、matrix-normal profile 适用性、同一数据估计 rho/covariance 后 plug-in bootstrap 的 null size、MBB wraparound/L=8 风险及 1%/5% MC 精度；审阅需附逐式图文与脚本/测试路径。若 reviewer 同意再决定是否需要新、独立于开发集的 null DGP/seed manifest 与确认样本量；不要继续沿用这五格 12-panel generator 调参。即使 synthetic calibration 通过，D04 reference 仍需显式获准、candidate-blind 的 E-chain immutable snapshot、真实 PP/A4P source/sink 与 t/window convention、依赖/来源收据和独立物理 review。D06 的 bounded block-risk estimand 与 SLSQP/degree-4 对照、D11 degree-4 算符合同亦尚不能用本审查关闭；三项保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed，不启动 GPU/QUDA。

### 2026-11-28 Optimize 采用共享 core 实数输入校验

此前 D06 iid 与 Markov 两个 risk decision 的复数 cast、bool/string coercion、超范围整数异常，现统一调用 [`core/numerics.py`](../../core/numerics.py) 的 `as_real_float_array`。共享 helper 还拒绝超出 float64 精确整数范围 `[-2^53,2^53]` 的整数，随后仍由 Optimize 原有 `[0,1]` score support、失败 mask 和风险 contrast 检查负责领域判定。Markov metadata scalar finite check 同样复用 `as_finite_real`，schema/evidence 的阶段语义未改。

文字流程：`shared exact-real conversion -> Optimize iid/Markov [0,1] validation -> failure=maximum loss -> separate contrast/support and gamma-TV checks -> decision or ABSTAIN`。核心数值 helper 与 Optimize D06 定向用例合计 **86 passed**；PR #6 全套 CPU tests **513 passed**。同一 core helper 也被 Pion、Wilson 调用，并已写入 [`doc/framework_extensibility.md`](../../doc/framework_extensibility.md) 作为可复用扩展点。此项只关闭数值类型旁路；不校准 bounded block-risk coverage、不认证 macroblock chain、D04 reference、paired production solver 或 D11 SU(3) operator。两个用户选定比较臂、`r_star=10/9` 与 D04 风险比 estimand 均保持不变；`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 no-launch source map 纳入共享数值依赖

共享 helper 被 D06 iid/Markov reader 导入后，Optimize 的 `draft_plan._source_paths()` 曾漏掉 `core/numerics.py`；因此 no-launch 报告虽含两个调用方源码，却不记录决定其转换边界的依赖。现把 helper 加入 `TaskSpec.dependencies`/`source_hashes` 共用清单和逐字节 retained snapshot，测试也要求 `snapshot_core_numerics.py` 与计划哈希一致。静态 AST 本地 import 闭包核对为 22 项声明（21 个 Python 文件加合同 JSON）、21 个 Python 依赖全部在清单内、无未列出的本地 Python import、缺失文件为 0；报告仍是 `DRAFT_NO_LAUNCH`、`data={}`、`launch_allowed=false`。

文字流程：`_source_paths -> SHA-256 TaskSpec dependencies -> retain same source bytes -> AST local-import closure -> compare every digest -> DRAFT_NO_LAUNCH`。`tests/test_optimize_draft_plan.py` 与 PR #6 当前全仓 CPU suite **515 passed**，`git diff --check` 通过。该检查证明 no-launch 草案所声明源码的身份与闭包，不证明 D04 数据有效、D06 覆盖率/链依赖、solver 成本公平、D11 生产 SU(3) 算符，亦不创建运行器。

**下一步交接：**任何真实 runner/evaluator 建立后，复用这张来源依赖图并从同一 immutable input snapshot 产生 D04/D06/D11 summary 和三臂 paired receipt；不可只 hash entrypoint 而漏掉本地 import。仍需独立获准 E-chain reference、dependence/calibration receipt、trainable-W/SLSQP/Chebyshev 配对 solver 结果与分阶段成本，以及 reviewed SU(3) link/operator receipt。缺任一项则不读 sealed IDs、不启动 GPU/QUDA，保持两个比较臂、bounded block-risk estimand、`NOT_READY/UNCERTIFIED` 与 `physical_score=null`。

### 2026-11-28 D04 profile-rho 多峰候选诊断记录

继续补强上述 stationary matrix-normal profile 候选的可审计性：`_profile_common_rho_candidate` 现在在返回值中记录固定 81 点网格的间距、两端点候选、每个被网格分辨的局部极小的括区/精化结果，以及最终候选来自端点还是局部精化。返回的 interpretation 明确说明：被选择的是“端点与网格分辨极小中的最低者”，有限网格无法排除网格间未采到的窄极小，也不构成全局最优证明。

新增 `tests/test_optimize_d04_ar1_profile_rho.py::test_profile_candidate_records_and_compares_all_grid_resolved_minima`，将 profile objective 替换为有两个分辨极小的确定性双井函数，核对两个极小均被精化并保留、最终选中较低者、网格间距正确，且返回文本带有未采样窄极小的限制说明；另以单调 objective 核对端点最优会标记为 endpoint 和 `boundary_hit=true`。文字诊断流程：`[-0.95,0.95] 固定网格 -> 检测网格局部极小 -> 在相邻网格括区内 bounded refine -> 与两个端点比较 -> 返回每个候选及来源标签 -> 明示有限网格局限/边界`。这是一项优化器/报告契约单元测试，不是新增合成 calibration panel，也没有重跑/调参任何历史 DGP、seed 或物理输入。定向测试 `python -m pytest -q tests/test_optimize_d04_ar1_profile_rho.py` 为 **6 passed**。

仍不把此候选接入冻结的 D04 bootstrap runner，也不把 `boundary_hit=false` 解释为模型适用或校准通过。后续如要进入数值比较，必须在批准且独立于方法开发的 calibration snapshot 上，与 pooled OLS 同 panel 比较 rho recovery、profile 多峰/边界及 tail calibration，并由独立统计 reviewer 审查 profile 假设和不确定度；真实 E-chain reference、source/sink convention 与依赖凭据仍未提供。D04 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed input 不读取，GPU/QUDA 不启动。

### 2026-11-28 D11 Chebyshev candidate 的数值入口与来源闭包

对已选 degree-4 Bernstein/Chebyshev CPU candidate 做入口审计后，发现 `lambda_fraction` 与 Gaussian `alpha` 等 scalar 经裸 `float`/`np.asarray(dtype=float)` 转换，会接受数字字符串/布尔值；同时 D11 报告虽保存 candidate/kernel 源码快照，却没有保存其新调用的共享 `core/numerics.py`。现将 control points、scaled spectral coordinate、Gaussian `alpha`、`ftol` 与 operator tolerances 接到共享 exact-real/finiteness validator；所有合法值域与 `b4=1, 0≤b0≤…≤b4` 合同不变，非法输入早于算子计算拒绝。

测试新增 control/coordinate/alpha/tolerance 的 bool、numeric-string、complex negative controls。D11 spectral-response report、framework candidate registration 与 source-math audit 现在都把 `core/numerics.py` hash 入 contract/source map，并分别保留 `snapshot_core_numerics.py`；旧报告不改写。文字流程：`controls/fraction/scalar tolerance -> exact-real conversion -> Bernstein/range/positive-tolerance checks -> degree-4 Chebyshev CPU matvec -> report manifest covers baseline + kernel + core numeric helper -> D11 physical gate still abstains`。这是接口一致性和来源闭包改进，不是 GPU 执行、SU(3) determinant/provenance 证明或 production objective 结果。

历史记录：当时四文件专项合计 **36 passed**，随后 PR 精简删除了仅检查示例图/文本/hash 的 `test_optimize_chebyshev_baseline_report.py`；保留的三个代码/合同测试未在删除后重跑。PR #6 当时全仓 CPU suite **525 passed in 83.43 s**。这些历史测试结果不能替代独立 production-link/operator review、SU(3) receipt、D04 reference、paired D06 trainable-W/SLSQP/Chebyshev 风险与成本或 GPU/QUDA authorization；状态继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-28 PR #6 跨任务 CPU 回归更新

Wilson C-lane compatibility adapter 与 shared C snapshot reader 的最新改动后，PR #6 当前整仓 CPU suite 为 **532 passed**。Optimize 的 D04/D06/D11 代码和研究合同未被本轮 Wilson adapter 修改；本次全套回归覆盖了它们与 shared core 的联合导入/测试状态，但仍只是软件回归。文字流程：

~~~text
D11 strict numeric/source closure + D04/D06 frozen CPU contracts
  -> shared repository suite including Wilson C reader
  -> 532 tests pass
  -> confirm software compatibility only; no E-reference, paired solver, SU(3) production receipt, or physical score
~~~

Optimize 继续保持 NOT_READY/UNCERTIFIED、physical_score=null；D04 E-reference/GOF independent review，D06 获准 paired solver 与 dependence receipts，D11 SU(3) source/operator review 和真实设备执行仍未闭合。

### 2026-11-28 D04 bootstrap resolution 的自批运行预算

我按用户“自行给出输入、自己批准”的要求，对现有 D04 synthetic screen 作出本地继续/停止决策，并冻结下一次新 calibration candidate 的 Monte Carlo 分辨率预算。当前屏查的 inner `B=39` 最小 rank p-value 是 `1/(B+1)=0.025`，因此不能检查 D04 合同中的 `p>=0.01` 边界，也不能产生有效的 1% size 结论；12 个 outer panels/stratum 的 1%/5% Wilson intervals 仅用于方向筛查。**不重跑同一 generator/seeds，也不把现有 60 panels 重新解释为确认性校准。**

若之后另有预先冻结的新 DGP/seed plan、拟合规则和候选方法，inner bootstrap 固定 `B=999`（rank resolution `0.001`），避免 p 值网格本身压在 1% 门槛以上。按二项比例正态近似，真实 rejection rate `p=0.01` 时要让 95% Monte Carlo 半宽不超过 `0.005`，outer 独立 panels 至少需 `ceil(1.96² p(1-p)/0.005²)=1522`；我取整到 **2000 panels/stratum**，使 1% 率的近似半宽约 `0.0044`。同样精度若还要求 5% 率半宽 `0.005`，约需 **7299** panels/stratum；因此该 2000-panel 方案只把 1% tail 设为主要 MC 精度目标，5% 结果仍附精确区间且不作为同精度声明。

按当前五个压力 strata、三种 bootstrap 方法计，新方案要约 `5×2000×3×999=29,970,000` 个内层拟合，未计 outer 拟合和失败；这是规划量而非已运行结果。现阶段**不批准**把该量直接投到当前 `B=39` 方法/模型上：先冻结并审计可进入下一轮的 null calibration protocol，再用新 seed 做小型无调参 pilot 估时；若仍无法解释 D04 reference-fit 的校准目标或资源，则停在 software/synthetic evidence，不开 GPU/QUDA、不读 sealed input。这里的本地自审和自批只决定试验预算与方法分流，不能替代独立统计 review、candidate-blind E-chain、PP/A4P source/sink 与依赖来源收据。

文字流程：`现有 B=39 screen -> 1% p-resolution 不足 -> 冻结 B=999 / 2000 outer per stratum 的新候选预算 -> 显示约 29.97M inner fits 的成本 -> 只有候选方法/DGP/seed 再冻结后才测时和运行 -> 物理 D04 仍等独立 E-chain`。该决定不改动 D04 reference contract、D06 `r_star=10/9` 与 trainable-W 对 same-budget SLSQP / degree-4 Chebyshev 两条比较，也不升级 Optimize 的 `NOT_READY/UNCERTIFIED` 或 `physical_score=null`。

### 2026-11-28 Optimize/Wilson 冻结报告哈希复核

为核实本地待审 PR #6 所依据的既有诊断没有在连续迭代中被静默改写，我按每个报告自己的清单重新读取 D04 dependence screen 与 Wilson F 五-strata screen。D04 的 10/10 captured source snapshot、18/18 report artifacts 均匹配；Wilson 的 root manifest 264/264、S1–S5 各 16/16 captured sources 与 49/49 分层 artifacts 全部匹配，合计 **617/617**。文字流程：`冻结报告 manifests -> 读取每条声明路径的当前 bytes -> SHA-256 重算 -> 与保存的 digest 逐项比较 -> 617/617 matched`。该复核只证明当前 checkout 内快照和已保存文件与其 manifest 一致；它不证明 snapshot 是独立/获准的生产源，不重跑 DGP，不验证 chain 或 SU(3) physics，也不增加 D04 reference/Optimize baseline 或 Wilson force receipts。

PR #6 当前 GitHub 状态仍为 OPEN，复核时 head `a06ecd91e3a83fc19b4ece6b2e66f82d6cde2f41`，没有 review 或 conversation comments。本轮在同一工作树执行 `PYTHONDONTWRITEBYTECODE=1 python -B -m pytest -q -p no:cacheprovider tests`，结果 **532 passed in 75.65 s**；这是当前源码的软件回归快照，不是 D04 校准、真实 E-reference、paired solver 或 Wilson force 的物理证据。不把该哈希检查或软件回归当作 gate closure。Optimize 仍保持两条用户要求的比较臂、bounded block-risk estimand、`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed data closed。

### 2026-11-28 PR #6 跨任务 CPU 回归：有限时间基态力反例后

在 Wilson F-lane 新增正谱有限时间非唯一性构造及 positivity-only 宽区间诊断后，重新运行当前 PR #6 全仓 CPU suite：**543 passed in 76.98 s**。这比 532 项快照多了 4 项 Wilson 定向测试；Optimize 的 solver / D04 / D06 / D11 实现与合同保持原样。新 Wilson 报告只证明正谱有限矩可有不同 ground force，并给出带 `a_t E_0>=0` 前提的宽 positivity interval；不产生任何 Optimize 的 reference、solver-risk、成本或 GPU 证据。

文字流程：`Optimize 双比较臂与 D04/D06/D11 合同 + Wilson finite-time positive-spectrum witness -> 全仓 CPU regression -> 543 passed -> 仍需独立 E-reference、获准 paired solver receipt、SU(3) 生产算符 review`。因此此项只更新软件兼容性快照；Optimize 三个 gate 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。下一步若没有开放的 Optimize development package，不重复 CPU toy labels 或旧 seeds，也不以这次跨任务回归宣称研究完成。

### 2026-11-28 PR #6 跨任务 CPU 回归：条件 Wilson Q/gap screen 后

Wilson 新增条件正谱 effective-energy 区间、四角 `Qmax/Delta_min` bias bound 与图文报告后，PR #6 全仓 CPU suite 为 **551 passed in 78.10 s**；相较上一节 543 项快照新增 8 个聚焦 Wilson 检查，其中含对“绝对力反例不改变同一 transfer matrix 下 stout-minus-identity 基态差”的直接回归。新结果仍只是 synthetic CPU evidence，不增加 Optimize 的 D04 reference、D06 学习型 smear/SLSQP/degree-4 Chebyshev 配对风险或 D11 SU(3) 算符审阅证据。文字流程与边界见[Wilson 条件力区间报告](../wilson_loop/f_lane_gap_overlap_force_screen_20261128_v1/README.md)。Optimize 继续保留两项比较和 bounded block-risk estimand，维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；不要把跨任务测试通过计作 Optimize gate closure。


### 2026-11-28 跨任务回归：Wilson 绝对 stout 基态力合同修正后

PR #6 全仓 CPU suite **557 passed in 83.44 s**，包含 Wilson F-lane 将 primary 改为绝对 stout ground force、identity 改作 shared-spectrum consistency diagnostic、4 角主预算传播、schema-v3 summary reader 与 joint-fit output field 的回归。该变化没有修改 Optimize 的 D04 reference、D06 `r_star` 或学习型 smear / SLSQP / degree-4 Chebyshev 比较规则；该测试结果也不提供 Optimize 的 reference、solver-risk、预算差或 SU(3) 算符证据。

文字流程：`Optimize 合同保持冻结 + Wilson estimand/schema 修正 -> 全仓 CPU regression -> 557 passed -> Optimize gates 仍需各自的研究证据`。Optimize 仍保留用户要求的两条比较臂与 bounded block-risk estimand，维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；不得把跨任务软件回归计作 Optimize gate closure。

### 2026-11-28 跨任务回归：Wilson 绝对力 delta interval screen 后

Wilson F-lane 新增绝对 ground-force 的解析 delta 梯度与未校准区间，并用 24 个独立 omitted-state synthetic panel 发现该近似仅 4/24 覆盖真值；图、输入/源码快照与 hashes 已保存在 [`f_lane_absolute_force_coverage_20261128_v1`](../wilson_loop/f_lane_absolute_force_coverage_20261128_v1/README.md)。本轮当前 PR #6 checkout 全仓 CPU suite **559 passed in 81.39 s**。文字流程：`新增 Wilson absolute-force diagnostic + 两项回归 -> 559 CPU tests passed -> Optimize contracts unchanged`。这只是跨任务软件兼容性和 Wilson synthetic 方法诊断，不产生 Optimize 的独立 E-reference、D06 配对 solver-risk/成本、SU(3) 算符审阅或生产授权证据。Optimize 仍保留 trainable-W 对同预算 SLSQP 和 degree-4 Chebyshev 两项比较、bounded block-risk estimand，状态 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 PR #6 跨任务回归：Wilson 绝对力 full-refit MBB screen 后

Wilson F-lane 新增 6 个 AR(1) omitted-state panel 的 absolute-force full-refit MBB 屏查：234/234 bootstrap fits 有效，MBB interval 6/6 覆盖 toy truth，但 interval median width 是 delta 的约 5.2 倍且 B=39 只能给 sample range，不能称校准。PR #6 当前 checkout 全仓 CPU suite **563 passed in 81.74 s**。这仅验证软件回归和 Wilson 一套 synthetic DGP；不提供 Optimize 的 candidate-blind E-reference、D06 配对 solver-risk/成本、SU(3) 生产算符审阅或 GPU/数据授权证据。文字流程：`Wilson absolute-force MBB 234 full refits -> 6/6 覆盖但区间约宽 5.2x -> 563 CPU tests -> Optimize contracts/gates unchanged`。Optimize 仍保留 trainable-W 对同预算 SLSQP 与 degree-4 Chebyshev 两项比较、bounded block-risk estimand，状态 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 PR #6 cross-task regression after Wilson state-count sensitivity screen

Wilson's 12-panel matched-`N_t=32` 2/3-static-state screen and four helper regressions were added while Optimize's contracts stayed frozen. The updated full PR #6 CPU suite passes **567 tests in 82.19 s**. This only checks software compatibility: it adds no D04 candidate-blind E-reference, D06 paired trainable-W/SLSQP/Chebyshev risk or cost evidence, D11 production SU(3) operator review, or authorization. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

### 2026-11-28 PR #6 cross-task regression after estimator-matched three-state pilot

Wilson's finite-`N_t` 2-vacuum × 3-static-state candidate, noiseless forward identity checks, one-panel synthetic fit report and four new focused tests leave Optimize contracts unchanged. The full PR #6 CPU suite now passes **571 tests in 84.00 s**. This is software compatibility only; it supplies no D04 E-reference, D06 paired solver risk/cost, D11 production operator review, or data/GPU authorization. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

### 2026-11-28 PR #6 cross-task regression after three-state identifiability screen

Wilson added a five-stratum deterministic synthetic identifiability screen and three generator-contract tests. Full PR #6 CPU suite passes **574 tests in 78.07 s**. The screen found a full-rank weak-ground-overlap fit whose force point is displaced by about 5.1% of toy truth; this is a Wilson model-sensitivity counterexample, not Optimize evidence. Optimize's D04/D06/D11 contracts remain unchanged and `NOT_READY/UNCERTIFIED`; no E-reference, paired risk/cost, production operator review, sealed input or GPU authorization was added.

### 2026-11-28 PR #6 cross-task regression after conditional Wilson overlap-profile screen

Wilson tested a local Gauss-Newton force profile under three hypothetical ground-overlap floors. Only 2/18 local grid points passed the nonlinear-fidelity screen, none of the three floor grids closed an interval, and absence of an independent floor receipt correctly abstained. The updated full PR #6 CPU suite passes **576 tests in 78.85 s**. This is a Wilson synthetic-method result only; Optimize receives no D04 reference, D06 paired solver-risk/cost, D11 production operator evidence, or authorization. Its two comparisons and bounded block-risk estimand remain unchanged, with `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.

### 2026-11-28 PR #6 cross-task regression after Wilson analytic-Jacobian profile pilot

Wilson added an analytic Jacobian for the finite-`N_t` 2-vacuum × 3-static model and an exact-force nonlinear conditional profile. Its Jacobian matches central differences at `8.82e-12`; the one-panel nominal profile still excludes toy truth for floors 0 and 0.045, and the 0.075 case is grid-clipped. The full PR #6 CPU suite passes **578 tests in 76.96 s**. This adds no Optimize D04 reference, D06 paired risk/cost, D11 production operator evidence, or authorization; Optimize's comparisons, bounded block-risk estimand and `NOT_READY/UNCERTIFIED` state are unchanged.

### 2026-11-28 PR #6 cross-task regression after six-panel Wilson profile screen

Wilson's exact nonlinear force profile was screened over six fresh weak-overlap synthetic panels: 72/72 cells and 144/144 starts were valid, but empirical truth containment was 2/5 for no floor and 3/6 for an oracle toy floor of 0.045; Wilson 95% binomial intervals are broad, so the result is not calibrated. The updated full PR #6 CPU suite passes **582 tests in 76.52 s**. Optimize's D04/D06/D11 contracts and comparisons are unchanged; it gains no reference, paired-risk/cost, production operator or authorization evidence.

### 2026-11-28 PR #6 cross-task regression after Wilson multi-stratum profile abstention map

Wilson added 12 new profile panels across baseline, near-degenerate, omitted-vacuum and dependent/unequal-variance toy strata, reusing the six weak-overlap panels. It found 195/216 valid profile cells and 380/432 valid starts; the near-degenerate and omitted-vacuum strata had **0/3 complete profiles** under the generator-truth oracle floor, so this is an abstention/numerical-stability result rather than a coverage estimate. The full PR #6 CPU suite passes **584 tests in 78.57 s**; the focused Wilson profile/Jacobian tests pass **8 tests in 1.76 s**. This is synthetic Wilson evidence and does not change Optimize's D04 reference, trainable-W vs same-budget SLSQP and degree-4 Chebyshev contrasts, bounded block-risk estimand, or any D11 production-operator evidence. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.

### 2026-11-28 PR #6 cross-task regression after Wilson continuation retry

Wilson retried 13 failed near-degenerate/omitted-vacuum oracle-floor cells using the nearest valid force neighbor as a second start. Three cells were recovered, all in the near-degenerate stratum; only 3/26 continuation starts were valid. The near-degenerate complete-profile count rose from 0/3 to 1/3, but its one eligible interval still missed toy truth; omitted-vacuum remained 0/3 complete. A read-only receipt audit found all 26 cold-invalid and all 23 failed continuation starts hit the `nfev` cap while retaining local rank 66/66; worst Jacobian condition number was `1.10e10`. Full PR #6 CPU suite: **588 passed in 78.37 s**; focused Wilson profile/continuation checks: **12 passed in 1.14 s**. This is a solver-abstention diagnostic on reused Wilson toys; Optimize's D04/D06/D11 contracts, both requested comparison arms and bounded block-risk estimand remain unchanged. No Optimize reference, paired risk/cost, operator review or authorization was added; status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

### 2026-11-28 PR #6 cross-task regression after Wilson stationarity and dogbox comparison

Wilson recomputed scaled projected gradients from 49 saved failed profile endpoints, then compared TRF and dogbox on the same six synthetic panels. Dogbox raised valid starts from 0/26 to 13/26 for cold starts and from 3/26 to 13/26 for neighbor starts, but complete profiles stayed 1/3 in near-degenerate and 0/3 in omitted-vacuum; the only interval still missed toy truth. The updated full PR #6 CPU suite passes **588 tests in 80.02 s**; both new diagnostic scripts compile and report artifact hashes verify. This is synthetic Wilson solver evidence only. It adds no Optimize D04 reference, D06 paired trainable-W/SLSQP/Chebyshev risk or cost evidence, D11 production operator review, or authorization. Optimize keeps both requested comparison arms and bounded block-risk estimand; status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.

### 2026-11-28 paired D06 cost-ledger reducer

为填补“未来三臂结果虽有 score reader、但 setup/training 与每块求解成本还没有统一账本”的软件缺口，新增 [`paired_cost_accounting.py`](paired_cost_accounting.py)，并把它纳入 no-launch RunSpec draft 的 SHA-256 dependency/snapshot map。账本要求 trainable-W、同预算 SLSQP、degree-4 Chebyshev 三臂共享一个 `input_manifest_sha256` 与 `seed_plan_sha256`；逐臂记录协议 hash、device、precision、thread count、software versions 与 clock policy；每臂都必须逐个覆盖冻结 `planned_block_ids`，状态保留 `valid/failed/abstained`，每个阶段记录 objective/gradient calls 与秒数。`setup/training` 等 shared costs 单独列出并完整计入单个 task-batch total；每块 `solve/inference/I/O/failure_recovery` 成本单独聚合，失败恢复仍计时，不把训练成本摊到未来未批准的多个任务。只有全部 planned block rows 存在且三臂环境字段相同，才给 full-batch walltime ratio；否则返回明确的 incomplete/environment/invalid abstention，ratio 置空。hash 字段只作格式校验，不认证签发身份、来源或物理有效性。

文字流程：

~~~text
shared input-manifest + seed-plan hashes
  -> trainable-W / same-budget SLSQP / degree-4 Chebyshev arm receipts
  -> exact planned-block IDs + per-block valid/failed/abstained + calls/timing
  -> matched device / precision / threads / software / clock policy
  -> full setup + training + solve + inference + I/O + failure-recovery batch costs
  -> complete & comparable: expose paired cost ratios; otherwise abstain with no ratio
~~~

四项新增 cost-ledger 测试覆盖完整批次（含失败臂成本和 shared training charge）、漏块弃权、运行环境不匹配、负时间/布尔调用数/重复 block ID 负控；no-launch draft 测试也确认新 reducer 被纳入源码快照。PR #6 当前 Optimize 专项 `python -m pytest -q tests/test_optimize*.py` 为 **203 passed in 53.46 s**；`py_compile` 与 `git diff --check` 通过。该项只提供严格汇总接口和 synthetic schema fixtures；没有运行真实 solver、读取 measurement/sealed 数据或测硬件成本。后续必须由实际 paired-results producer 从同一授权 snapshot 填入完整三臂账本，并同时交付 D04 E-reference、D06 risk/依赖 receipts、D11 SU(3) operator review 与必要授权。Optimize 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-28 paired cost ledger 的 aggregate overflow fail-closed 修正

对已加入的 [`paired_cost_accounting.py`](paired_cost_accounting.py) 做极端合法输入审计：每行 seconds 即使各自有限，跨 block 的 phase sum、全任务六阶段总和仍可能溢出 float64；一个极小正 trainable-W denominator 也可能让有限 numerator 的 cost ratio 变成 `inf`。现以 `math.fsum` 检查每次累加及最终 batch sum，任何 aggregate overflow/non-finite 均返回 `ABSTAIN_COST_LEDGER_INVALID`；比例若非有限则置空并返回 `ABSTAIN_COST_RATIO_UNDEFINED`，不把 `inf` 当作巨大但有效的比较值。

文字流程：`finite per-row phase seconds -> guarded aggregate by phase -> guarded all-phase batch total -> complete comparable arms -> finite full-batch ratio; any overflow/non-finite -> abstain with null ratio`。新增两项负控分别让两个 `1e308` block costs 在 aggregate sum 溢出、以及 `1e308/1e-308` cost ratio 溢出；连同之前四项账本测试共 **6 passed**。本轮与 Wilson pivot-chart 定向测试合计 **11 passed**；`py_compile` 与 `git diff --check` 通过。此修正仅加固账本归约，不含真实 paired solver receipt、设备时间或 Optimize 物理结果；D04 E-chain reference、D06 三臂配对风险/依赖收据、D11 SU(3) production review 与必要授权仍未提交，Optimize 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-28 PR #6 全仓 CPU 回归：cost-ledger overflow 与 Wilson pivot chart 后

本轮新增 paired cost ledger aggregate-overflow/ratio-overflow 两个负控，并将 5 项 Wilson largest-component phase-chart 方法检查纳入当前仓库；PR #6 全仓 `python -m pytest -q tests` 为 **599 passed in 83.58 s**。这是 CPU 软件兼容性回归，不是 D04 reference-fit calibration、D06 trainable-W/SLSQP/Chebyshev 风险或真实成本证据，也不提供 D11 SU(3) production review。`physical_score=null`，sealed inputs closed。Wilson 相位图详细结果见 [`../wilson_loop/f_lane_three_static_pivot_chart_20261128_v1/README.md`](../wilson_loop/f_lane_three_static_pivot_chart_20261128_v1/README.md)。

### 2026-11-28 PR #6 cross-task regression after Wilson paired phase-chart fit screen

Wilson added an analytic-Jacobian paired point-fit screen on 12 reused synthetic panels; the profile-advance gate did not pass because the largest-pivot chart lost valid starts in two strata. One regression also checks exact fixed-operator-0 / zero-pivot equivalence and its analytic Jacobian. The current full PR #6 CPU suite passes **600 tests in 89.08 s**; the focused Wilson chart file passes **6 tests in 1.08 s**. This adds no Optimize D04 reference fit, D06 paired trainable-W/SLSQP/Chebyshev risk or hardware cost, D11 production SU(3) review, or authorization. Optimize's two requested comparisons and bounded block-risk estimand are unchanged; status stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.

### 2026-11-28 PR #6 cross-task regression after Wilson exact-zero chart stress

Wilson exercised the fixed operator-0 and largest-component charts on 9 exact-zero synthetic panels across three noise levels, with 3 paired oracle starts per panel. The fixed and pivot charts were valid for 21/27 and 24/27 fits respectively, with both valid on 18/27; pivot rescued six fixed-chart failures but lost three fixed-valid fits. Every failed optimizer hit its evaluation cap while retaining local rank 67/67. The plotted overlap estimates show that exact representability does not imply noisy-data recovery: the pivot fit's median `|Z_0|` increased with noise, while the fixed chart sat at its finite positive floor. This is a three-seed method-feasibility screen, not interval coverage or a Wilson physical result. The Wilson report and TODO contain the graph, metric table, full planned denominator, failure attribution, and first-attempt startup error receipt.

No Optimize results are changed: D04 E-chain reference, D06 bounded-risk calibration and paired trainable-W/SLSQP/degree-4-Chebyshev risk/cost evidence, D11 production operator review, and required authorization remain open. The Optimize contract and estimand stay unchanged; status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Full PR #6 CPU regression after this diagnostic passes **603 tests in 82.18 s**; the exact-zero focused file passes **3 tests in 0.93 s**. These are cross-task software regressions only and add no Optimize physics evidence.

### 2026-11-28 PR #6 cross-task regression after Wilson matched-`N_t=32` initialization

Wilson reused its nine exact-zero panels and replaced oracle starts with per-radius three-state fits using only the same panels' matched-`N_t=32` matrices. All **18/18** initializers passed their local rank rule, but the fixed chart then had **15/27 valid, 9 failed, 3 out-of-bounds abstentions**; the largest-pivot chart had **20/27 valid, 7 failed, 0 abstentions**, with both valid in **10/27** paired starts. The diagnostic identified one exact domain mismatch: a low-noise initializer returned target `|Z_0|=1e-8`, while the fixed full-fit chart requires `|Z_0|>=6.144e-6`; pivot chart can store that component as a non-pivot coordinate. All 16 nonvalid fits reached the 2,000-evaluation cap while retaining rank 67/67. The plotted seed-level force errors are similar and do not establish an estimator or coverage advantage. See the Wilson TODO/report for the complete per-noise table, data-flow graph, source/artifact hashes and first-run serialization-error receipt.

Optimize receives no new evidence: D04 E-reference, D06 bounded-risk calibration and paired trainable-W/SLSQP/degree-4-Chebyshev risk/cost, D11 production operator review, and authorization remain open. Its estimand and comparisons are unchanged; status stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Full PR #6 CPU suite: **606 passed in 82.30 s**; the focused initializer tests: **3 passed in 0.97 s**. This cross-task regression is CPU/software-only.

### 2026-11-28 PR #6 cross-task regression after Wilson per-transition hybrid chart

Wilson tested a per-transition initializer-based chart on one previously reused exact-zero panel. Hybrid retained operator 0 for 10/12 transitions and switched two out-of-domain transitions to operator 2; exact re-encoding changed the model by at most `5.55e-17`. It completed 2/3 starts, with the remaining start reaching the `nfev=2000` cap at rank 67/67; global largest-pivot completed 3/3 on the saved paired baseline. The graph and report explicitly label this as a single-panel numerical feasibility diagnostic, not a calibrated advantage.

No Optimize evidence or contract changed: D04 candidate-blind E-reference, D06 bounded block-risk calibration plus paired trainable-W/SLSQP/degree-4-Chebyshev risk and full cost receipts, D11 production SU(3) operator review, and required authorization remain open. Both requested Optimize contrasts and the accepted bounded block-risk estimand stay frozen; `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. The Wilson hybrid tests pass **2/2 in 1.05 s** and full PR #6 CPU suite passes **608 tests in 83.47 s**. This cross-task regression is CPU/software-only and adds no Optimize physical evidence.

### 2026-11-28 PR #6 cross-task regression after fresh Wilson hybrid activation screen

Wilson added six fresh synthetic panels (three exact-zero truth, three op0-safe control) and 54 paired chart fits. The `N_t=32` initializer never put `|Z_0|` near the fixed-fit floor, so the hybrid selected zero alternate pivots and was exactly the fixed-op0 parameterization; its predeclared primary-promotion gate also failed because its median valid-fit force-point error was higher than global pivot in both strata. Report hashes verify 29/29 artifacts and 13/13 source files. The full PR #6 CPU suite passes **610 tests in 86.07 s**; the two generator-contract tests pass. This is synthetic Wilson method evidence only.

Optimize is unchanged: D04 candidate-blind E-reference, D06 calibrated bounded block-risk and paired trainable-W/SLSQP/degree-4-Chebyshev risk/cost evidence, D11 production operator review, and required authorization remain open. Both requested Optimize contrasts and the accepted bounded block-risk estimand stay frozen; `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. No Optimize physical evidence, production/sealed data, GPU or QUDA was added.

### 2026-11-28 PR #6 cross-task regression after Wilson hybrid activation/rescue

Wilson added the 24-panel initializer activation audit and a conditional 30-start chart comparison. On the trigger-selected set, fixed op0 abstains on all 30 out-of-bounds starts; global pivot has 26/30 valid full fits and hybrid has 27/30. The hybrid strict primary-promotion gate does not pass because its median toy-force point error is slightly higher, despite one more valid fit and one fewer max-evaluation failure. The two reports include figures, complete denominators, source captures and verified artifact/source hashes. The activation render was recovered from retained rows without rerunning its fits.

The final full PR #6 CPU suite passes **613 tests in 82.89 s**; the activation-focused tests pass **3/3**. This is cross-task software and synthetic method evidence only. No Optimize inputs, models, estimands, contracts, or results changed: D04 candidate-blind E-reference, D06 bounded block-risk calibration plus both requested trainable-W contrasts and paired cost receipts, D11 reviewed SU(3) production operator evidence, and data/compute authorization remain open. Optimize stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.

### 2026-11-29 PR #6 cross-task regression after Wilson overlap-bound × spacing screen

Wilson added a fresh six-stratum screen crossing exact-zero / `e^-13` below-bound / `e^-11` above-bound operator-0 truth with nominal / compressed excited-state spacing, using 24 paired panels and 216 full-fit chart rows. Hybrid never activated because every matched-`N_t=32` initializer returned `|Z_0|=0.02456–0.06394`; global pivot completed 63/72 starts versus fixed/hybrid 54/72, while the hybrid promotion gate failed. All 45 fit failures reached `max_nfev=2000` with rank 67/67. The report graph, per-fit rows, raw panels and hashes are in [`../wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md`](../wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md); artifacts **84/84** and sources **12/12** match.

The new Wilson generator-contract tests pass **2/2**, and the complete PR #6 CPU suite passes **615 tests in 85.04 s**. This verifies integration and deterministic synthetic input generation only; it adds no Optimize D04 E-reference, D06 bounded-risk calibration / paired trainable-W versus same-budget SLSQP and degree-4 Chebyshev risk-cost receipts, or D11 production SU(3) operator review. Optimize's two contrasts and accepted bounded block-risk estimand remain unchanged; D04/D06/D11 gates remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed. No production or sealed input, GPU or QUDA was accessed.

### 2026-11-29 cross-task update after Wilson low-noise activation boundary

Wilson's new `noise=0.0003` synthetic screen did not trigger chart-rescue fits: `21/24` per-panel initializers succeeded; three `R=2` fits at compressed spacing hit their `nfev=1000` cap with local rank `18/18`, leaving **63/72** chart starts evaluable and **9/72** explicitly N/E. All 63 evaluable starts remained inside fixed-chart bounds, so the predeclared conditional fit denominator was zero. The report and graph separate initializer failures from non-triggered starts; retained per-start fields explicitly distinguish `IN_BOUNDS`, `OUT_OF_BOUNDS`, `NOT_EVALUABLE`, hybrid pivot selection and rule trigger states. All rows were recovered from retained panel captures, not rerun. Hash closure is 85/85 artifacts and 15/15 source files. See [`../wilson_loop/f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1/README.md`](../wilson_loop/f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1/README.md).

This cross-task diagnostic changes no Optimize model, estimand, gates or results and provides no evidence for bounded block-risk calibration. The accepted paired comparisons remain trainable-W versus same-budget SLSQP and degree-4 Chebyshev, with bounded block-risk as the target estimand. D04 candidate-blind E-reference, D06 minimum-effect/calibration plus paired risk and full cost receipts, and D11 SU(3) production operator contract/review remain open. Current validation in this change is report reconstruction, source/artifact SHA-256 verification and `py_compile`; no test suite was run in this turn. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed; no GPU or production data was accessed.

### 2026-11-29 cross-task update after Wilson transition-level chart-status reader

Wilson's F transfer-trace consumer now emits one explicit bounds status for each of its 18 `(R,m,n)` transition overlap vectors, alongside the existing 24 q/h/x cells. A single deterministic fit-summary-shaped fixture includes an operator-0 lower-bound failure rescued by a pivot, an all-components-below-bound case, and a non-pivot rectangular-coordinate overflow that hybrid does not rescue; a non-finite transition is separately retained as `NOT_EVALUABLE`, with its four dependent q/h/x cells failed rather than silently dropped. The versioned v2 report includes the status map, CSV, source/input snapshots and complete hash manifests; see [`../wilson_loop/f_lane_transfer_trace_status_20261129_v2/README.md`](../wilson_loop/f_lane_transfer_trace_status_20261129_v2/README.md).

The Wilson transfer-reader focused suite passes **14 tests**; the reader and report generator compile, report/source/artifact hash checks pass, and `git diff --check` is clean. This is a software-interface diagnostic only. No Optimize D04 E-reference, D06 bounded block-risk calibration or paired trainable-W/SLSQP/Chebyshev risk-cost receipt, D11 production SU(3) review, or authorization was added. Optimize's agreed contrasts and estimand remain frozen; D04/D06/D11 stay `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.

### 2026-11-29 D11 source audit refresh and conditional self-review

Current-source replay found that the retained 2026-11-25 audit report no longer bound the active `candidate_contract.py`, `chebyshev_baseline.py`, and `core/numerics.py` versions. I kept that report as history and wrote a fresh source/math audit to [`results/optimize_gaussian/d11_operator_contract_audit_20261129_v1/README.md`](../../results/optimize_gaussian/d11_operator_contract_audit_20261129_v1/README.md). Replay denominator is **7 valid / 0 failed / 2 abstained of 9**; all source hashes now match the current checkout and all report artifact hashes validate. The two abstentions remain physical SU(3) link provenance/determinant receipt and production objective/RunSpec integration.

文字推导与数据流：`unitary periodic shift T_i -> H_i=T_i+T_i†-2I=-(T_i-I)†(T_i-I) -> -4I<=H_i<=0; sum over 3 directions gives spectrum(H)⊂[-12,0] -> y=1+H/12 in [0,1] -> ordered Bernstein controls make 0<=P4(y)<=1 and P4'(y)>=0 -> G=1.6I+0.1H commutes with P4(H) -> unnormalized G²P4(H)G² is positive with response <=1.6^4`。我批准这个**带明示假设的数学/CPU候选合同**：U(3) unitary 足以证明谱界，周期边界与三空间方向是必要假设，`6.5536` 只在确有 `H=0` 模态时是该端点响应。此为本 agent 的源码和推导复核，不是独立研究者签署、SU(3) 数据收据或生产算符认证。

D11 定向 audit、Chebyshev matrix-free/dense 对照和 candidate-contract 回归共 **36 passed**；audit generator 编译，`git diff --check` 通过。Optimize 的 D04 candidate-blind E-reference、D06 bounded block-risk 的真实 paired solver/risk/cost receipts、D11 生产 link receipt/RunSpec 接入和相应独立审阅仍未完成，sealed inputs 继续关闭；因此继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-11-29 Wilson 主估计量交叉复核与报告闭包

交叉审阅发现 Wilson 旧 gap/overlap 报告生成器将 `stout-minus-identity` ground-force difference 写成当前 F 主估计量；现行 `lane_contract_v2.json`、`force_budget.py` 与 `force_summary_reader.py` 实际一致地采用 **absolute stout ground-state discrete static force**，identity 只作 shared-spectrum consistency/comparison diagnostic。PR #6 已修正生成器、重出固定 toy fixture 的 scope-corrected 图文报告，并添加回归验证；旧 v1 保留为原样历史证据。图和完整分母见 [`../wilson_loop/f_lane_gap_overlap_force_screen_20261129_v2/README.md`](../wilson_loop/f_lane_gap_overlap_force_screen_20261129_v2/README.md)。这是跨任务合同一致性修复，不增加 Optimize D04 reference、D06 paired solver/risk/cost、D11 生产 SU(3) receipt 或授权；Optimize 的两个对照、bounded block-risk estimand、`NOT_READY/UNCERTIFIED` 与 sealed-data closed 均不变。

### 2026-11-29 cross-task update after Wilson producer→reader integration

Wilson 现将 full two-sector candidate result 实际送入 q/h/x transfer reader；图文、96-block synthetic input、source/artifact hashes 与 producer-consumer denominator 见 [`../wilson_loop/f_lane_producer_reader_integration_20261129_v1/README.md`](../wilson_loop/f_lane_producer_reader_integration_20261129_v1/README.md)。reader 重算 24/24 cells，比较 72 个 q/h/x 输出分量，最大差为 0；producer 和 reader 复用同一公式 helper，因此它只证明 schema / axis / byte-capture / serialization 闭环。Wilson 聚焦 tests 为 **24 passed**，全 PR #6 CPU suite **623 passed in 92.17 s**；没有 raw production、GPU/QUDA 或 sealed input。

Optimize 无新物理证据，D04 candidate-blind E-reference、D06 bounded block-risk 校准与 trainable-W / same-budget SLSQP / degree-4 Chebyshev 的配对风险和成本收据、D11 生产 SU(3) operator provenance / RunSpec / reviewer 仍开放；两项比较和 accepted bounded block-risk estimand 保持不变。`NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-29 Wilson raw-to-summary source-byte closure

Wilson 接着把 producer 自己记录的 raw `manifest / NPZ / lane-contract` 哈希与 consumer 所见的同一 immutable snapshot 逐项相连：现捕获 6 个独立来源路径（producer 与 consumer lane-contract 是分开捕获、内容相同的两个文件），校验 producer manifest 的矩阵/contract hash 和 split，再交给 q/h/x reader。报告 [`../wilson_loop/f_lane_producer_reader_integration_20261129_v5/README.md`](../wilson_loop/f_lane_producer_reader_integration_20261129_v5/README.md) 保存完整 byte flow 与 `24/24` cell、`8` transitions、72 个共享 helper 一致性量，以及独立有限 `N_t` 公式直接复算的 `24/24` cells、`168` 个分量量；raw-byte 篡改在计算前被拒。manifest 三种内部交叉字段即使重新绑定外层 hash 也都被负控拒绝；Wilson 定向 tests 为 **27 passed**，当前 PR #6 全套 CPU suite **626 passed in 99.40 s**。该软件闭环不认证文件作者、exporter 物理约定或物理覆盖率，也没有 production Wilson 输入。

Optimize 的输入合同和两项 comparisons 没改变。D04 candidate-blind E-reference、D06 三臂真实 paired bounded-risk / 依赖校准 / 全成本 receipt、D11 生产 SU(3) operator bytes / RunSpec / independent review 仍未完成；保持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed inputs closed。Wilson v4 distinct-source-path diagnostic 后重跑 PR #6 全套 CPU suite 为 **623 passed in 117.76 s**，Wilson 定向测试 **24 passed**；这是 software regression，不提供 Optimize D04/D06/D11 证据，也未触及 GPU/QUDA、生产或 sealed inputs。

### 2026-11-30 理论约束补充：D04 保守拟合检验与 D06 有界配对判别

这轮把能由模型结构确定的统计路线写成可复核的条件结论，不添加 E-chain 或 solver 观测，也不改用户已选的两项比较、`r_star=10/9`、bounded block-risk estimand 或 D11 四阶 Chebyshev 合同。

**可共享的路径块依赖推导。**若实际 Markov sampler `P` 有平稳分布 `pi`，以固定 nonoverlap 路径长度 `L` 构造 macroblock 链 `K_L`，则 `||K_L^k-Pi_B||_2=||P^((k-1)L+1)-Pi||_2`，从而 `gamma_ps(K_L)=sup_k[1-||P^((k-1)L+1)-Pi||_2^2]/k`。有来源审查的 `m`-step contraction `||P^m-Pi||_2<=beta<1` 允许取 `k=1+ceil((m-1)/L)` 得到 `gamma_ps(K_L)>=(1-beta^2)/k`。因此 D06 的五配置 macroblock `gamma_ps` receipt 可由实际 updater contraction、固定 config→macroblock 映射及附带证明导出；不能由间距、ESS、toy AR(1) 或已有 bootstrap 来填。burn-in 初律若有 L2 warm-start `M`，`b` 个 macroblock 后 `TV<=M/2*beta^floor(bL/m)`；确定性冷起点另需证明。训练先于独立 evaluation 冻结；同链选择须作条件初律或增广链证明。这个替代证明能省去单独拟合 macroblock 转移矩阵，但不创造 updater、`pi`、收缩率或初始 TV 收据。

图文流程：`真实 updater 与平稳律 -> m-step operator-norm receipt -> 固定 5 配置 macroblock -> 推导 gap 与 burn-in TV -> 现有 D06 三臂同块 bounded-risk/cost reducers`。实际 D06 仍需两项 comparator 共用的 configuration/block IDs、冻结候选与 RNG、失败全计入、独立审阅 hash。

**D04 GOF 的纯理论保守备选。**给定主窗选出的 `d` 维观测向量、真正已知的协方差 `Sigma`、高斯噪声和模型包含真实均值时，全球最小化 GLS 残差 `Q_min=min_theta (y-m(theta))^T Sigma^-1 (y-m(theta))` 满足 `Q_min<=Z^T Z~chi2_d`；因此 `p_conservative=P(chi2_d>=Q_min)` 是超均匀的有限样本检验。使用完整数据维数 `d`，不扣拟合参数数，通常比常规 `d-p` GOF 更保守。只有认证到全局最小值或其有效下界时该 `p` 才保守；当前三起点局部 least-squares 不能自动提供此保证。现 reader 的 covariance 来自有限相关配置样本再 shrink/floor，也不满足“已知 Sigma + Gaussian”的前提；这个结论不能替当前 `gof_p_approx` 取得 reference pass。它只能作为未来经审阅的已知协方差/全局优化方案或独立 calibration 对照；否则继续使用预冻结 nested/block calibration，保留所有 refit 失败分母。

**D06 风险阈值的等价有界 contrast。**若每个 paired block 的冻结 loss `X_b,c, X_b,W` 均在 `[0,1]`，定义 `D_b,c=X_b,c-(10/9)X_b,W`，则 `D_b,c` 落在 `[-10/9,1]`，且在 `R_W=E[X_W]>0` 时，`R_c/R_W>10/9` 等价于 `E[D_c]>0`。这给 Markov path-block Bernstein 一个不除以随机小分母的判别式：对两 comparator 做总 alpha 分配、同时给 `E[D_c]` 正 LCB，并给 `R_W` 正 LCB。它保持同一个最小改善门，但推断统计量不同于合同目前的跨 block-length ratio-hull；在修改合同版本并完成覆盖校准、失败/零风险处理审阅前，只列为候选敏感度路线，不能替代现行判定。

**下一位实施者与状态。**先取得 open、候选盲 E-chain snapshot，核对 source/sink 与 PP/A4P fold，再选择已知协方差是否真可提供；否则对估计 covariance 的 GOF 做独立校准。D06 先接实际三臂 paired producer 和 full cost ledger；若想用 `D_c` 直接界而非 ratio hull，单独建预注册版本和图文覆盖诊断。D11 的 `H` 谱界和 Bernstein 四阶正性已由源码审计给出条件证明，SU(3) provenance、RunSpec 与成本仍属经验收据。当前所有这些替代理论都不生成物理数据或授权；D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-30 路径块依赖恒等式的有限状态矩阵审计

把前述路径块提升推导落实为独立 CPU 屏查：[`path_block_markov_operator_screen.py`](../path_block_markov_operator_screen.py) 枚举两个非可逆与一个非均匀可逆的正三态转移核，长度 `L=1,2,3` 的不重叠路径块及 `k=1,2,3,4`。修正后的块核包含连接相邻块的 `P(x_L,y_1)` 转移；`L=1` 另有直接回归要求块核逐项等于原 `P`。

图文、逐项 CSV、转移矩阵、协议和 SHA-256 清单见[报告](../path_block_markov_operator_20261130_v1/README.md)。36/36 个算子范数比较最大绝对差 `1.11e-16`；9/9 个选定 `k=1+ceil((m-1)/L)` 的直接 pseudo-gap 贡献均不小于 `m` 步下界；9/9 个首状态与整路径块初始 TV 比较最大差 `2.08e-17`。生产依赖收据为 planned/valid/failed/abstained=`1/0/0/1`。新增路径块测试 **3 passed**；与 Wilson F 代数屏查一起聚焦回归 **13 passed**，编译检查通过。

这只核验有限状态矩阵代数和当前实现的路径索引；不估计 HMC/Optimize chain 的 `pi`、contraction `beta`、初始律或 burn-in。D06 仍须获准同快照、固定五配置 macroblock 映射、真实 updater/stationarity/contraction 与初始 TV receipts，再接入三臂 trainable-W / same-budget SLSQP / degree-4 Chebyshev 风险及完整成本账本。D04 candidate-blind E-reference/独立 GOF calibration、D11 生产 SU(3) provenance/RunSpec/review 仍缺；两个比较、bounded block-risk estimand 与 `r_star=10/9` 不变。Optimize 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

完成本轮改动后 PR #6 工作树全套 `PYTHONDONTWRITEBYTECODE=1 python -B -m pytest -q -p no:cacheprovider tests` 为 **639 passed in 101.52 s**；path-block 与 Wilson envelope 定向用例 **13 passed**，两个新报告 artifact hashes 分别 **9/9** 匹配，`py_compile` 与 `git diff --check` 通过。全套回归只证明 CPU 软件兼容性，不关闭 D04/D06/D11。

### 2026-11-30 ILDG/JLDG exact-geometry catalog check

扩展 Pion 来源审计时查询了 JLDG/ILDG 公布的 QCDml facet catalog：用目录的 `size=16/16/16/16` 格式调用 ensemble 查询 API，结果是空数组；catalog 当前列出的 size facet 也不含该几何。查询只读取 ensemble metadata，没有拉取配置文件。可从[JLDG 数据目录](https://www.jldg.org/ildg-data/index.html)进入[facet catalog](https://www.jldg.org/facetnavi/)复核。这是对该目录的可重复覆盖证据，不是“全球无此 ensemble”的证明。

对 Optimize 的影响是缩小了找到兼容 S16T16 source 的已审目录范围，但 D04 还需要同快照 `kappa=0.14` 的 PP/A4P correlators 与 candidate-blind E-reference；D06 要配对三臂与实际 chain/block receipts；D11 要 production SU(3) links/operator provenance。仅凭 catalog metadata 或另一个几何/作用量都不能填这些 receipt。文字诊断：`catalog query (one exact geometry) -> 0 candidate records -> source gate 1/0/0/1 -> no raw bytes consumed -> D04/D06/D11 remain NOT_READY/UNCERTIFIED`。没有访问 sealed split 或改变两项比较、bounded block-risk estimand、`r_star=10/9`、`physical_score=null`。

同一轮只读扫描 canonical project checkout 的 `.cache` 目录结构：扫描到的唯一任务缓存目录是 `.cache/pion_projection/propagators/`，该目录在四层文件清单中无文件；没有 `.cache/optimize_gaussian/`。因此 Optimize 当前 host 未发现缓存的 correlator/reference/solver bytes，计划 source gate 仍为 `1/0/0/1`。这是本地路径盘点，不证明其他挂载点或公开 archive 均不存在，也没有尝试读取 sealed bytes、生成 synthetic replacement 或启动训练；D04/D06/D11 与两项 comparison 维持原合同及 `NOT_READY/UNCERTIFIED`。

### 2026-11-30 D06 TV-aware Markov reader：非可逆有限状态联合覆盖屏查

为核验当前 `bounded_block_risk_markov.py` 的 `three events + one initial-law TV payment`，新增 [`d06_markov_tv_calibration.py`](d06_markov_tv_calibration.py)、[四项测试](../../tests/test_optimize_d06_markov_tv_calibration.py)和完整[图文诊断](d06_markov_tv_coverage_20261130_v1/README.md)。此项是明确有限状态 synthetic DGP；不读 solver、lattice、production、GPU/QUDA 或 sealed data，且不产生 `physical_score`。

**链与初态可精确核对。**一条 state 代表一个不重叠五配置 scored macroblock，转移矩阵为非可逆 circulant `P=[[.1,.7,.2],[.2,.1,.7],[.7,.2,.1]]`，平稳分布 `pi=(1/3,1/3,1/3)`。非平稳首个 scored block 的 law 为 `nu=(pi_0+.01, pi_1-.01, pi_2)`，其 TV 距离精确为 `delta_0=.01`。非平凡特征值平方模为 `.31`，且 `(1-.31^k)/k<=1-.31`，所以 `gamma_ps=.69` 在 `k=1` 取得；代码将 `.69` 作为该宏块链的 gap 下界输入 reader。该 exact finite-state chain 与此前 synthetic AR(1) screening 不同。

**冻结两个同路径 risk panels。**两 panel 复用完全相同的 2,000 条路径，每条 5,000 个宏块。threshold-boundary panel 取 `R_W=.30` 且两个 comparator mean risk 都为 `(10/9)R_W`，两 paired contrasts 真值都为 0；strong-effect panel 取 SLSQP 与 degree-4 Chebyshev block loss 常数 `.65/.70`，其 paired contrast 真值为 `.3167/.3667`。三事件是 `R_W` 正下界与两个 comparator contrasts；`alpha_total=.05`，对联合 path event 一次扣 `delta_0=.01` 后，`alpha_stationary=.04`，每事件 alpha=`.04/3`。

**实测屏查结果。**每 panel 的 simultaneous lower-bound coverage 都是 `2000/2000=100%`，95% Wilson Monte Carlo 区间为 `[0.998083,1]`。边界 panel conditional release=`0/2000`，其 release-rate 95% MC 区间 `[0,0.001917]`；strong-effect panel release=`2000/2000`，MC 区间 `[0.998083,1]`。path-decision 分母合计 planned/valid/failed/abstained=`4000/4000/0/0`；每 panel scored-block 分母=`10,000,000/10,000,000/0/0`。这表明当前 conservative bound 在此链上保守且能分开大效应；Wilson 区间仅表示有限模拟的 Monte Carlo 波动，不验证 Markov theorem 假设，也不替代实测 solver 的 D06 风险校准。

图左显示两个 panel 的 simultaneous LCB coverage 与 nominal 95% 线；图右显示阈值处 false release 上界与强效应 release rate。文字流：`解析 P/pi/gamma_ps -> nu 首态及 TV=.01 -> 同链三臂 5-config macroblock scores -> reader 扣一次 TV 并以 .04/3 分配三事件 -> 检查 joint lower-bound coverage 和阈值/强效应 release`。report 保留逐 path CSV、协议、随机种子、4 个 source snapshots、4/4 source hashes、11/11 artifact hashes。第一次作图暴露 Wilson MC interval 在全成功样本上因浮点舍入出现 upper < observed proportion 的 `2e-16` 边界误差；修正为输出区间显式包含观测比例，并新增零成功/全成功边界测试。

新增定向测试 **4 passed**；全 PR #6 CPU suite **650 passed in 105.30 s**（planned=650、failed=0、skipped=0）。随后仅调整 source snapshot 相对路径、不改模拟逻辑；对最终脚本重新生成报告并复跑定向测试 **4 passed**，`git diff --check` 通过。最终报告 source hashes **4/4**、artifact hashes **11/11** 均匹配。剩余工作不是再重复这个已核验 toy chain：D06 仍需开源/获准的同 snapshot 三臂 trainable-W、same-budget SLSQP、固定强 Chebyshev raw output，固定共同 block IDs/RNG、真实失败率和 total-cost ledger，以及对应 paired-macroblock chain 的 updater、stationarity、gap/TV receipts 与独立审阅。D04 candidate-blind E-reference/GOF calibration 与 D11 SU(3) operator/RunSpec source receipts 也仍未到位。保持两项 Optimize comparison、bounded block-risk estimand、`r_star=10/9`、`NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed inputs closed。

### 2026-11-30 exact-geometry literature search: candidate metadata is not an E-reference package

The source audit identified three published quenched SU(3), plaquette-action studies at `beta=6.0` reporting mainly or exactly `16^4` volumes: Ueda et al. report periodic BC, 100 configurations and per-configuration translated Wilson-loop averages ([manuscript](https://inspirehep.net/files/ed776755d1f0c5cb86b679a24a741d5c)); Yamamoto reports 500 configurations and jackknife errors for a mainly `16^4` Wilson-loop/static-potential study ([arXiv:0906.2618](https://arxiv.org/abs/0906.2618), §4); Allés et al. report 150 configurations with a stated update cadence and thermalization ([Fermilab paper](https://lss.fnal.gov/archive/1997/pub/fermilab-pub-97-169-t.pdf), §2.1). These are useful metadata leads only. The searched public pages did not expose a raw configuration package or the required PP/A4P correlator arrays.

For Optimize, matching pure-gauge geometry/action alone is insufficient: D04 still requires same-snapshot zero-momentum PP-even and local A4P-odd correlators at `kappa=0.14`, configuration/trajectory IDs, and a candidate-blind E-chain independent of score/evaluation; D06 requires actual paired outputs from trainable-`W`, same-budget SLSQP, and degree-4 Chebyshev; D11 requires its own production link/operator provenance. The JLDG public catalogue currently describes full-QCD releases and is not evidence that the required historical correlator package is present ([JLDG dataset index](https://www.jldg.org/ildg-data/index.html)). No paper-level plot or reported ensemble average can supply the raw paired-block denominator, source hashes, solver costs, or dependence receipts.

Text flow: `paper metadata -> geometry/action candidate only -> no captured PP/A4P/E-chain bytes or paired solver package -> D04/D06/D11 source gates remain open -> no confirmatory run`.

Next executor: search only for a public/authorized byte-level release or a saved local source manifest; if found, capture immutable bytes and prove split/chain independence before invoking existing readers. On D06, retain both contrasts and the bounded block-risk estimand, all planned IDs and failed/abstained arms, and full setup/training/solve/recovery cost. On D11, bind exact spatial-link/operator bytes and SU(3) provenance to the RunSpec. If no such source appears, stop source hunting at this documented coverage boundary and do not generate surrogate production data. D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

### 2026-11-30 理论输入冻结：D04 非线性 GOF、D06 双 estimand、D11 近似酉误差

**目标：**冻结可用于后续开放数据的推断路线；**输入：**当前 D04 观测向量/非线性谱模型、D06 两个既定 comparator、`r_star=10/9`、三臂同块 bounded scores 和 D11 `H`/Bernstein-Chebyshev 定义；**交付：**每个结论的数学前提、拒绝方向与图文验收物；**完成判据：**方法结论不越过缺失的 E-chain、paired solver、SU(3) provenance、独立审阅或授权门。

**D04 GOF 的保守有限样本结论。**若一条事前固定的 `d` 维观测向量满足 `Y~N(mu(theta_*), Sigma)`，`Sigma` 是真正已知的均值协方差，且正确均值属于当前候选谱模型 `Theta`，则 `Q_min=inf_{theta∈Theta}(Y-mu(theta))^T Sigma^{-1}(Y-mu(theta)) ≤ Q(theta_*)~chi2_d`。所以以完整支持维数 `d` 而非 `d-p` 算出的 survival tail 可作为保守 GOF p-value；若真协方差有零模，应先在 rank-`d` 支持空间白化。使用样本估计后再 shrink/floor 的 covariance 不是已知 `Sigma`，非线性共享质量、边界和近简并也不提供精确 `chi2_(d-p)` 分布。当前 `gof_p_approx` 只能保持诊断量。当前三起点局部优化返回 `Q_hat≥Q_min`，直接把 `Q_hat` 代入 chi-square tail 会偏向过度拒绝；若要拒绝模型，须给 `Q_min` 的认证下界并证明它高于门槛。一个 `Q≤门槛` 的可行解只足以说明兼容；完整 mass interval 还需对 `Theta_conf={theta:Q(theta)≤chi2_(d,1-alpha)}` 作全局包络。未锁定的窗/态数选择另需同时校准或外层独立校准样本。图应同时给各窗的 `Q` 与门槛、全局界与局部解差、refit planned/valid/failed/abstained 分母。

**D06：两个 comparison、两个 estimand 分开报。**研究合同 v1 的 `D06_effect_threshold` 仍定义未截断 raw risk；用户另外接受 bounded block-risk 作为独立 estimand，不能用它替 raw-risk ratio 背书。对每个五配置 macroblock，固定 `X_{b,theta}=mean_{t=2..5} min((q_theta(t)-1)^2,1)∈[0,1]`；任何计划内 solver failure 统一给该臂 `X=1` 并留在分母。仍分别比较 `same-budget SLSQP` 与 `degree-4 Chebyshev` 对 trainable-W。bounded lane 的 `R_W=E[X_W]>0` 且两条 `E[X_c-(10/9)X_W]>0` 等价于**bounded risk ratio**都超过 `10/9`；不能将该结论写成原始无界 `R_theta` 的 10% 改进。Markov 路线同时构造三项单侧事件（共享的 `R_W` 正下界、两个 paired contrasts 正下界），总 `alpha=0.05`。仅在三事件是同一完整路径函数、共用首态 TV 收据 `delta_0` 时，从路径级失败预算扣一次 TV，再把 `0.05-delta_0` 分三；不同链或不同首态必须提供联合 TV 证明，`delta_0≥0.05` 直接弃权。现有 2026-11-30 有限状态屏查覆盖的是方法实现/该确切 DGP，不能估计 gauge updater 的 `gamma_ps` 或生产 coverage。

若将来希望把 bounded lane 映射回 raw risk，令 `T_theta=E[(|q_theta-1|^2-1)_+]`，仅在同一 `q`、重采样分布、失败规则下有 `R_raw=R_bounded+T_theta`。对比较 `c`，`LCB(E[X_c-(10/9)X_W])- (10/9) U(T_W)>0` 是 raw-risk 差为正的一个充分条件；要报告有限 raw-risk ratio，还需证实 comparator 与 W 两侧 raw tails 均有限，并有 `R_raw,W>0`。近零 `A_theta f_0` 归一化会使 `q` 的尾部很重，bounded pass 不自动给这些尾界。校准输出须分开画 bounded ratio/paired-contrast LCB 与 raw-tail 包络，并显示三臂共同 IDs、失败和 abstain 分母、gap/TV receipts 与 full cost ledger。没有尾收据时，只报告 bounded estimand 的结果。

**D11：unitarity tolerance 不等于精确酉性。**若空间 hopping links 精确酉且空间周期，`H=sum_i(T_i+T_i†−2I)` 满足 `spec(H)⊂[-12,0]`，`y=I+H/12∈[0,1]`；Bernstein controls `0≤b_0≤…≤b_4=1` 给 `0≤P_4(y)≤1`、`P_4'≥0`，因此 `G^2 P_4(H) G^2` 为 PSD 且范数不超过 `1.6^4=6.5536`。该端点值仅在存在 `H=0` 模态时达到。当前 CPU helper 的 `allclose(U†U,I,atol=tolerance)` 是近似检查，不是精确酉证明。若每个 `3×3` Gram matrix 的谱范数误差不超过 `epsilon`，则 `||U||≤sqrt(1+epsilon)`，`d=(sqrt(1+epsilon)−1)/2`，并有 `spec(y)⊆[-d,1+d]`。正 `epsilon` 已把 `y` 推出 `[0,1]`；负响应反例须用 Bernstein controls `b=(0,1/4,1/2,3/4,1)`，其 `P_4(y)=y`，不是 `b=(0,0,0,0,1)`（后者给 `y^4`，在负端非负）。生产验收可二选一：绑定数学上 SU(3) 源并量化存储/算符运算的舍入传播；或用下面的扩大谱全区间正性约束，失败即拒绝，绝不事后 clipping。图文应画实际链路残差、扩大谱边界、`P_4` 及 sandwich response、dense/matrix-free差和实际 source hash。160 是每臂目标/梯度调用上限，不是 wall-time 或完整训练成本证明。

**共用 chain receipt 的严格式。**除了已有 `m` 步 contraction 加 warm-start 推导，理论上可接受经审计的 uniform minorization `P^m(x,.)≥epsilon*pi(.)`，从而 `||P^m-Pi||_2≤1-epsilon` 且初态 TV 至多 `(1-epsilon)^floor(n/m)`。此条件须对全部状态成立；其在 SU(3)/HMC 连续链上的常数可能过小而无用。配置间距、ESS、热化长度、synthetic Markov gap 均不提供 `epsilon` 或 `gamma_ps`。

文字验收流：`独立 E-chain bytes -> 固定 D04 vector/model -> 已知 Sigma 全局界或独立 nested calibration -> reference interval`；`同一授权三臂 snapshot -> 固定五配置 blocks -> X∈[0,1] 与失败惩罚 -> 3 个 simultaneous LCB -> bounded lane result / optional raw-tail bridge`；`SU(3) link bytes + residual proof -> H/y expanded interval -> P4 positivity -> same-budget 160-call runs + full costs`。优化图须标清 estimand、对比臂、P/V/F/A、alpha/TV 账本和不通过原因。

**原始数据入口的当前边界。**本地 `/data/jinchen/ensembles/S16T16` 与 PR #6 `.cache` 均不存在；`curl -I https://qcd.nersc.gov` 本轮失败为本 host DNS 无法解析。MILC 公共 slide 称 Gauge Connection “moribund” ([slide](https://indico.hiskp.uni-bonn.de/event/40/contributions/857/attachments/331/562/MILC_Configurations_Gottlieb.pdf), lines 11–13)，这说明旧入口不宜作为可执行依赖，不证明其他档案不存在。仍不得用论文汇总值或无授权登录替代 D04 PP/A4P E-chain、D06 配对三臂和 D11 SU(3) provenance。Optimize D04/D06/D11 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 理论依赖补充：D04 零模约束、D06 可用性预检、D11 扩大谱正性

**D04 singular covariance 的兼容条件。**若已知真实 Gaussian mean covariance `Sigma` 秩为 `d`、支持投影为 `Pi`，只在该 rank-`d` 支持空间计算 `Q(theta)=||Sigma^{+1/2}(Y-mu(theta))||²` 并用 `chi2_d` 的 `Q(theta*)` 覆盖。伪逆会忽略零模方向，所以候选模型另须满足 `(I−Pi)mu(theta)=(I−Pi)Y`；否则它不在 observation 的退化 Gaussian 支持上，不能因有限 `Q` 被算作兼容。完整置信集 `Theta_conf={theta:Q(theta)≤chi2_{d,1-alpha}, (I−Pi)mu(theta)=(I−Pi)Y}` 上对质量做全局包络。当前 covariance shrink/floor、非线性局部拟合与 `Q_hat` 仍只是诊断；若用尾矩截断或估计 covariance，必须换成经验证的相应有限样本校准。图在同一面板画支持空间椭球、零模硬约束、可行谱曲线与全局 `m0` 包络，标出 local optimizer 和完整 refit 分母。

**D06 bounded block-risk 的不可放行预检。**令 `r_W` 是 unit-width `[0,1]` 风险均值的全置信半径，`r_D` 是 contrast `X_c−r_star X_W∈[−r_star,1]` 的全置信半径，`f_W` 是 trainable-W 计划块中失败并按 `X_W=1` 计入的比例。要同时有 `LCB(R_W)>0` 与 `LCB(E[X_c−r_star X_W])>0`，至少必须有

```text
r_D + r_star * max(r_W, f_W) < 1.
```

理由是若所选场景的实际失败比例为 `f_W`，则 `mean(X_W)≥max(r_W,f_W)`，而 `mean(X_c−r_star X_W)≤1−r_star mean(X_W)`。因此该场景违反上式时，即便 comparator loss 全为最大值，当前 support-only bounds 也不可能放行。`f_W^upper` 若只是失败率上界，只能解释为“把上界当作压力测试的实现值”；这不能推出更低真实失败率场景也不可放行。要证明全失败率范围的 no-go，必须用最乐观 `f_W=0`（或有证据支持的失败率下界）仍得到非正 margin。相同 `N, gamma_ps, per-event alpha` 的 Bernstein 路径下半径按 support width 线性缩放，`r_D=(1+r_star)r_W`；若另加非同比例 shift penalty，就直接使用上面的实算 `r_D`，不要套线性等式。无失败的最乐观必要条件化为 `r_W<1/(1+2r_star)=9/29`。图画最乐观边界与 `f_W^upper` 压力场景边界两条线，显示只有前者可给全局 no-go。

**D11 近似酉 links 的可验证 Bernstein controls 备选。**若每条空间 link 均有可审的 `||U†U−I||_2≤epsilon`，令 `s=sqrt(1+epsilon)`、`d=(s−1)/2`，则 `spec(y)⊆[−d,1+d]`。对 `0≤b0≤…≤b4=1`，Bernstein 导数满足 `|P_4'(y)|≤4(1−b0)(1+2d)^3` 于此扩大区间；记 `c=4d(1+2d)^3`，若事前约束 `b0≥c/(1+c)`，则 `P_4(y)≥0`，且 `P_4(y)≤1+c(1−b0)`。由于 `G=0.4I+1.2y`，可用 `||G||≤1.6+1.2d` 得 `||G²P_4(H)G²||≤(1.6+1.2d)^4[1+c(1−b0)]`。此约束是新的 D11 operator variant；只有在 objective 仍有可行控制点、同 budget paired comparison 保持公平时才能启用，不得改写现有 exact-unitary baseline 的历史结果。需要记录 worst-link epsilon、算符级误差/Clenshaw roundoff、控制点可行率和全部成本。图须叠加 `[−d,1+d]` 响应下界、`b0` floor 与原 `[0,1]` response，并列 dense/matrix-free 误差及 full cost ledger；没有逐 link residual receipt 时不启用。

### 2026-11-30 D06 bounded-risk support-only design preflight 实现

将上节必要条件落为 `bounded_block_risk_markov_design_preflight(...)`。输入是冻结的计划 block 数 `N`、实际 paired-macroblock chain 的**假设/待审** `gamma_ps`、TV/alpha 以及事前设计情景 `f_W^upper`；函数明确不读 confirmation bytes，不把情景失败率伪装成观测结果，也不启动求解器。先按三个共同 Markov events 分配 `(alpha_total-TV)/3`，计算 `r_W` 的 `[0,1]` Bernstein radius 与 `r_D` 的 `[-r_star,1]` contrast radius，再返回

```text
margin = 1 - r_D - r_star * max(r_W, f_W_upper)
```

若配置的 `f_W^upper` 压力场景 margin 非正，但 `f_W=0` 的乐观 margin 仍为正，状态是 `STRESS_SCENARIO_UNINFORMATIVE`，只说明该高失败压力场景无法放行；只有连 `f_W=0` 的 margin 也非正，才标 `DESIGN_UNINFORMATIVE` 并排除整个失败率范围。正 margin 只表示“此必要条件没有排除”，不代表足够功效、coverage 或方法通过。输出同时附两种 margin、三事件 alpha、两半径和决策适用范围；缺 gap、TV 用尽 alpha、非法失败率均 fail-closed。第一版 preflight 定向回归为 **27 passed**；本轮扩展后的真实测试数见下方 2026-11-30 回归记录。

文字诊断：`事前 N/gamma/TV/alpha -> r_W/r_D -> f_W=0 optimistic margin + f_W^upper stress margin -> global DESIGN_UNINFORMATIVE / scenario-only STRESS_SCENARIO_UNINFORMATIVE / NOT_RULED_OUT -> 独立 calibration/paired runs`。这项只是解析低功效筛除器，不是对真实 optimizer failure 的预测；下一步如需设计图，只用公开声明的 `N × gamma_ps × f_W^upper` 网格生成情景曲线，并同时画 `f_W=0` 基线与 `margin=0` 临界线。生产 D06 仍缺同源三臂结果、实际失败分母、macroblock chain gap/TV、bounded-risk coverage 与完整 setup/training/solve/recovery 成本；trainable-W 对 same-budget SLSQP 和 degree-4 Chebyshev 两个对比均保持原约定，bounded block-risk 与 raw-risk estimand 仍分开，D04/D06/D11=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 D06 raw-to-bounded 风险桥的有限样本修正

`d04_bootstrap_risk` 在同一组 `B` 个 draws 上使用 `ddof=1` 样本方差，所以其样本风险与经验 population raw risk 的关系包含有限 `B` 修正：

```text
R_ddof1 = mean_b,t (q_bt - 1)^2 + mean_t(s_t^2 / B)
        = mean_b,t min((q_bt - 1)^2, 1)
          + mean_b,t ((q_bt - 1)^2 - 1)_+
          + mean_t(s_t^2 / B).
```

这里 `s_t^2` 是该 draw set 上 `ddof=1` 的方差；若目标定义为 bootstrap draws 的经验 population risk/`ddof=0`，最后项为零。任何 raw-tail bridge 还要求两边是同一 `q`、同一 draw/重采样权重、同一失败规则和同一抽样层。当前 D04 bootstrap q draws 与 D06 五配置 macroblock q 默认属于不同数据层，不能只凭 tail bound 跨层相减。图文诊断应在一个人工固定矩阵上并排画 raw empirical、bounded、tail excess 与 `s²/B`，并显示若更换抽样层桥接门即转 `ABSTAIN`；它只验证代数，不校准真实 tails。新增固定矩阵测试验证 `ddof=1` 的有限 draw 修正，属于恒等式测试。

本次 D06 preflight 更正增加 optimistic-zero-failure 与 configured-stress 两个 margin，区分全局 no-go 与仅压力场景失败。继续保留 bounded block-risk 为单独 estimand；不以该修正替代真实失败分母、三臂 paired IDs、gap/TV 和成本 receipts。Optimize 总状态维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 D06 scenario-scope / D04 risk-identity regression

本次目标回归覆盖新的双 margin 与 status scope、`f_W^upper=0.95` 仅触发 `STRESS_SCENARIO_UNINFORMATIVE` 的压力场景状态，而 `f_W=0` 仍给出正 margin；弱 gap 的零失败乐观 margin 才触发全局 `DESIGN_UNINFORMATIVE`。同一轮增加 D04 `ddof=1` 分解回归。PR #6 本轮定向集 **75 passed**，完整 CPU suite **688 passed in 100.77 s**。这些结果只验证 reducer/恒等式/输入拒绝；source、三臂 paired outcomes、链 gap/TV 与 full-cost receipts 仍缺。

### 2026-11-30 D11 近似酉链接的扩大谱 Bernstein 路径（opt-in CPU candidate）

精确酉合同默认不变；新增的路线要求调用方显式给出每条 spatial link 的谱范数残差上界 `epsilon >= ||U†U-I||_2`。令 `s=sqrt(1+epsilon)`、`d=(s-1)/2`，由 `||U||<=s` 得 `spec(H)⊆[-12(1+d),12d]`，即 `y=I+H/12` 位于 `[-d,1+d]`。对单调 Bernstein controls `0<=b0<=...<=b4=1`，代码计算

```text
c = 4*d*(1+2*d)^3
b0 >= c/(1+c)   (implementation advances one float64 step above the equality)
0 <= P4(y) <= 1 + c*(1-b0),  y in [-d,1+d]
G_alpha = I + alpha*(H+6I) = (1-6*alpha)I + 12*alpha*y
||G_alpha^2 P4(H) G_alpha^2|| <= max(|G(y_lo)|,|G(y_hi)|)^4 * [1+c*(1-b0)]
```

`approximate_unitarity_spectral_parameters(...)` 与 `approximate_unitarity_spectral_guard(...)` 返回扩大区间、解析/实际控制下限、response 上界和指定 `alpha` 的 sandwich norm 上界；`apply_filter`、matrix-free hopping/sandwich CPU apply 与 `fit_control_points_slsqp` 都有显式 `unitarity_residual_bound` opt-in。SLSQP 将 `b0` 下界作为实际 bound，并在结果中回报残差输入与控制下限；默认 `None` 路径、原 controls、D11 method default 与既有报告均不改写。matrix-free consumer 对当前链接逐个数值计算 `||U†U-I||_2` 并 fail-closed；这是 float64 diagnostic，不是带误差界的严格 residual certificate。理论输入 `epsilon` 仍必须由可审的生产 link source/roundoff receipt 支持。

**文字数值诊断（不是 QCD 数据）：**对 `alpha=0.1` 且 controls 取 `[b0_floor,max(b0_floor,0.25),max(b0_floor,0.5),max(b0_floor,0.75),1]`，float64 helper 给出：

| 假设 epsilon | y 区间 | b0 下限 | P4 上界 | sandwich norm 上界 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | `[0,1]` | 0 | 1 | 6.553600 |
| 1e-5 | `[-2.50e-6,1+2.50e-6]` | 1.0000e-5 | 1.000010 | 6.553715 |
| 1e-3 | `[-2.4994e-4,1+2.4994e-4]` | 1.00025e-3 | 1.001000 | 6.565075 |
| 1e-2 | `[-2.4938e-3,1+2.4938e-3]` | 1.00236e-2 | 1.010024 | 6.668951 |
| 1e-1 | `[-2.4404e-2,1+2.4404e-2]` | 1.01221e-1 | 1.101221 | 7.760024 |

文字流程：`captured link bytes + reviewed worst-link epsilon -> expanded H/y interval -> derive b0 floor -> fit only inside guarded coefficient set -> dense/matrix-free H and G sandwich equivalence/positivity check -> full paired-cost + production provenance gate`。定向 D11 files **36 passed**（source audit + Chebyshev candidate）；与 Wilson force reader/budget 回归合并 **83 passed**。早期 v1 audit 目录在本地 `results/` 被 `.gitignore` 排除，不应作为 PR 的唯一诊断链接；现以已跟踪的 [D11 operator contract audit v3](d11_operator_contract_audit_20261201_v3/README.md) 作可复核 handoff。v3 账本为 `11/9/0/2`，protocol/source 与 artifact SHA 清单随包保存，新增小正残差扩区间的回归及 float32 残差门诊断。测试覆盖 epsilon=0 回到 exact-unitary 区间、floor/response/sandwich 公式、SLSQP floor、近酉链接矩阵自由与 dense 对照、误差超界和不合规 controls 拒绝。历史 PR #6 全仓 CPU suite 曾为 **695 passed in 100.45 s**，当前较新的 D11 source audit/perturbation 测试另见本文件后文；`git diff --check` 通过。数值表只展示所列人工 epsilon 与 controls 的公式传播；没有真实 link、SU(3) determinant、生产 objective/RunSpec、roundoff certificate 或同预算对照，因此这个变体尚非选定结果，也不能替代用户冻结的 degree-4 Chebyshev/SLSQP comparisons。D04 candidate-blind reference、D06 paired risk/cost/dependence receipts、D11 生产来源/审阅仍开放；Optimize=`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 gpt-6.2-sol 理论复核：D04/D06 决策路径与 D11 小残差修正

这轮理论复核给出三个可以在 CPU/synthetic 层继续验证的候选，不改写 D04 reference 定义、D06 两个比较和 bounded block-risk estimand，也不降低生产门槛。

**D04：已知配置轴相关的 matrix-normal/Hotelling 候选。** 若独立 reference feature rows 满足 `X ~ MN(1 μᵀ, R, Σ)`，其中 `R` 是事前已知且正定的配置轴相关矩阵，`Σ` 是未知但正定的 feature covariance，令 `k=1ᵀR⁻¹1`、`μhat=1ᵀR⁻¹X/k`、`S=(X−1μhatᵀ)ᵀR⁻¹(X−1μhatᵀ)/(n−1)`。在 `n>d`、固定支持秩且没有数据选秩/shrinkage 替代 `S` 的条件下，`[(n−d)/(d(n−1))] k (μhat−μ)ᵀS⁻¹(μhat−μ) ~ F(d,n−d)`。可把该椭球与 D04 有序质量的全局 profile 集相交，形成 conditional reference/质量区间候选；现有 `PP/A4P` 主拟合器不替换。CPU 诊断应对 `R=I`、已知 AR(1) `R`、错用 `R=I`、估计 `R` 和重尾负控画覆盖率与全局质量包络。没有能证明 matrix-normal 和 `R` 的独立 E-chain receipt 时，结果只标 conditional/synthetic，不得给 D04 pass；不满足精确条件时回退到独立 nested calibration。

**D06：决策专用 IUT 可减少正风险门的保守性。** 对联合主张“trainable-W 的 bounded risk 为正，且相对 same-budget SLSQP、degree-4 Chebyshev 两个 contrast 都超过 `r_star=10/9`”，可用 intersection-union test：每个固定真值 comparison 的单侧检验各用完整 `alpha=0.05-TV`，复合原假设下至少一个已知为真的分量约束误放行概率即可控制联合放行错误。由于 `X_W≥0`，若 stationary `R_W=0`，固定路径上所有 `X_W` 几乎处处为零；出现超过事前数值容忍 `epsilon_num` 的计划块损失可作为正分母证据，首态偏离 stationary 的概率再由一次 TV 覆盖。此路线只支持联合 pass/abstain 决策，不产生风险数值的同时置信区间或 ratio interval；任何数值区间仍走当前三事件 Markov simultaneous route。先用近零风险、`R_W=0`、两 comparator 各自单独失败、`X_W=1` failure penalty 和错配 block ID 负控验证，再附 `P/V/F/A` denominator 与 IUT 逐项 alpha 文本图。

**D11：sub-ulp residual 修正已落地，仍非正式舍入证书。** `d=(sqrt(1+epsilon)-1)/2` 会在 `epsilon<ulp(1)` 时消去为零；代码现用代数等价的 `epsilon/[2(1+sqrt(1+epsilon))]`，并对非零扩展端点增加 float64 单步余量。`epsilon=1e-20` 负控已验证 `d>0`、`y`/`H` 区间确实外扩且 `b0` floor 非零。该 one-step margin 仍不是 directed interval arithmetic：生产 guard 需要同时向外包络 Gram residual、`H/y` 运算和响应值，再校验 dense/matrix-free parity、控制可行率、160-call 预算及全成本。当前新证据只来自 CPU helper，不绑定真实 SU(3) links 或 RunSpec。

文字诊断交付：`独立 E-chain -> (R,Σ) assumptions -> Hotelling-F calibration/negative controls -> global profile interval`；`同块三臂 -> X∈[0,1] -> IUT joint decision + TV -> pass/abstain`；`small epsilon -> stable d -> outward H/y endpoints -> guarded P4 -> CPU parity`。图或文本须显示所用覆盖条件、IUT 只放行不产区间的语义，以及 planned/valid/failed/abstained 全分母。三条都不能替代独立 E-reference、实际 paired solver outputs/成本/依赖 receipt、生产 SU(3)/roundoff receipt 或 review；D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 D11 sub-ulp follow-up regression

为保留先前 source snapshot，新增 [`d11_operator_contract_audit_20261130_v2`](../../results/optimize_gaussian/d11_operator_contract_audit_20261130_v2/README.md)，协议分母仍 `10/8/0/2`，source hashes **8/8** 与 artifact hashes **5/5** 匹配；`v1` 报告和其历史输入不覆盖。D11 定向测试 **37 passed**，D11 + Wilson evidence/force targeted set **86 passed**，全仓 PR #6 CPU suite **696 passed in 102.52 s**，`git diff --check` 通过。新增回归专门验证 `epsilon=1e-20` 不再被当作精确酉情形。CPU/source audit 不证明 directed-rounding residual receipt、SU(3) 生产来源、D04/D06 数据或物理比较；D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 D06 bounded block-risk decision-only IUT

将 gpt-6.2-sol 的联合决策候选实现为 [`bounded_block_risk_iut.py`](bounded_block_risk_iut.py) 和[七情景诊断](d06_bounded_block_risk_iut_20261130_v1/README.md)。它保留本 task 已冻结的 bounded block-risk estimand 与 `r_star=10/9` 两个对比，且不替换 raw-risk 主 estimand或三事件数值区间路径。由于 `X_W∈[0,1]`，若平稳 `E[X_W]=0` 则 `X_W=0` a.s.；在独立可审的绝对分数舍入误差上界 `epsilon_num=1e-12` 下，计划块出现 `X_W>epsilon_num` 可作正分母 witness。两个固定 contrast 各使用 `alpha_stationary=0.05-TV=0.049`，不在 SLSQP/Chebyshev 间再除以 2；任一复合 null 分量成立时 joint release 蕴含该固定点误拒，加入完整 scored-path `TV=0.001` 后界为 `0.05`。该接口只回报 pass/abstain，不产生风险置信区间或 ratio interval。

七个确定性构造格覆盖 joint pass、零风险、数值未分辨 near-zero 风险、SLSQP 单独失败、degree-4 Chebyshev 单独失败、trainable-W 算法失败并以 `X_W=1` 留在宏块分母、arm IDs 错配弃权。joint-pass fixture 的两个 contrast LCB 分别为 `0.338934` 与 `0.438934`；失败臂 fixture 的 W 风险 witness 仍在 planned block `0`，ID 错配则 paired macroblock planned/valid/failed/abstained=`16,384/0/0/16,384`。整体情景调用分母 `7/7/0/0`，物理测量分母 `0`。文字流：`同宏块 IDs -> 失败臂损失 1 -> X_W>epsilon_num? -> 两个各用 .049 的 Markov pointwise LCB -> 两项全正才联合放行`。定向 bounded-risk/Markov regressions **57 passed**。

**仍未认证：**`epsilon_num` receipt、真实 paired IDs/solver losses、实际 macroblock `gamma_ps`、初律 TV、candidate-blind reference 和授权 bytes 都不存在；hash 字符串只校验格式。该 IUT 不能给风险比数值或替代现有三事件 simultaneous bounds，也未接入 production evaluator。Optimize D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。后续只需 reviewer 复核零分母 witness 与 full-path TV 事件包含；遇到真实、获准同源 paired bytes 后再决定是否提供可选 decision-only 入口。

### 2026-11-30 D06 IUT 数值误差传播修正

子 agent 的理论压力例发现，v1 把 `epsilon_num` 用于 `X_W>epsilon_num` 的正分母 witness，却没有传播到 comparator contrast。若每臂保存分数满足 `|X_tilde-X|<=epsilon_num`，则

```text
| (X_tilde_c - r_star X_tilde_W) - (X_c-r_star X_W) |
    <= (1+r_star) epsilon_num,
LCB_exact >= LCB_observed - (1+r_star) epsilon_num - epsilon_float64.
```

现已在 [`bounded_block_risk_iut.py`](bounded_block_risk_iut.py) 对每个 IUT contrast 下界扣除此项，并另外扣 binary64 contrast/reduction margin；该 margin 仅是 IEEE-754 假设下的 CPU 工程包络，**不是可移植 directed-rounding 证书**，生产仍需 numerical-error receipt。分母 witness 仍用 `observed X_W>epsilon_num`，因为每臂绝对误差收据使真实分数严格为正。

**边界反例：**真实常数三臂 `(0.45,0.50,0.50)` 的两个 true contrasts 恰为零；若各臂误差可达 `.10`，观测 `(0.35,0.60,0.60)` 的 nominal Markov LCB 为 `.161306614`，旧 reader 会错误放行。新 reader 扣每项 `(1+10/9)*.10=.211111111` 后两项 LCB 都为 `−.049804497`，弃权。v2 八情景报告 [`d06_bounded_block_risk_iut_20261130_v2/README.md`](d06_bounded_block_risk_iut_20261130_v2/README.md) 以文本表展示这一行及其余零风险、单对照失败、最大失败惩罚、错配 ID 情景；源与 artifact hashes 随报告保存。定向 Optimize+Wilson CPU 测试 **31 passed**，包括该 boundary-null numeric negative control。

这修复的是有界分数数值误差进入 IUT 下界的确定性传播；不构造 `epsilon_num` receipt、不提供 coverage、也不认证实际 score arithmetic。实际误差若是 per-arm 异质上界，应按 `epsilon_c + r_star*epsilon_W` 替换共同上界公式；验证源仍须绑定 raw q、loss map、排序后的三臂 macroblock IDs、失败标记与完整拟合/恢复分母。D06 两个用户指定基线、`r_star=10/9`、bounded estimand、原始风险比 estimand 和其 coverage gate 均保持独立；物理状态仍 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

### 2026-11-30 D04 known-R matrix-normal / Hotelling-F CPU follow-up

实现了条件方法 helper [`d04_matrix_normal_hotelling.py`](d04_matrix_normal_hotelling.py)、可复现模拟 [`d04_hotelling_known_r_diagnostic.py`](d04_hotelling_known_r_diagnostic.py) 和[图文报告](d04_hotelling_known_r_20261130_v4/README.md)。helper 对 `X∈R^(n×d)` 与事前固定 `R` 计算 GLS 均值和未正则化 `S`，仅在 `n>d`、`R`/`S` 严格正定时返回 `d(n−1)/(n−d) F_{d,n−d}(1−alpha)` cutoff；不会将估计的 `R`、shrinkage 或伪逆静默当成 exact 路径。主 D04 PP/A4P reader 和当前主拟合器未替换。

**图 1 左：条件覆盖模拟。** 每个情景计划/有效/失败/弃权为 `2500/2500/0/0`，`n=24,d=3,alpha=.05`；点为经验覆盖，横线为 Wilson 95% Monte Carlo 区间，红虚线为名义 95%。`R=I` 正确已知时为 `2373/2500=94.92% [93.99%,95.71%]`；真实 AR(1) `rho=.65` 且正确已知 `R` 时为 `2395/2500=95.80% [94.94%,96.52%]`。错把同一 AR(1) 当 `R=I` 时只有 `851/2500=34.04% [32.21%,35.92%]`；用同面板估计 `rho` 后仍套 exact cutoff 为 `2073/2500=82.92% [81.39%,84.34%]`。经同一 AR(1) 行变换的标准化 elementwise t5/t3 创新分别为 `95.68% [94.81%,96.41%]` 与 `95.20% [94.29%,95.97%]`：这两个特定负控没有表现欠覆盖，不支持把“重尾一定欠覆盖”写成普遍结论，也不证明其他重尾/依赖情形有效。每个 MC 区间只量化有限模拟误差，不覆盖方法误设偏差。

**图 1 右：两态质量投影示例。** 使用当前 reader 的 27 维 periodic PP-even/A4P-odd 两态设计，在人工 `n=64`、已知 AR(1) `rho=.4` 样本上对 `m0∈[.001,.8]` 共 161 点扫描，每个 `m0` 再 profile 55 个有序 `m1` 网格点和无约束线性振幅。真实 `m0=.31` 落在 accepted 网格中；Hotelling cutoff 为 `82.2650`，accepted ground-mass grid hull 是 `[.001,.4005]`，最低端 `.001` 仍被接受；另有一个独立 profile 的 `m0=0` 候选 quadratic form `31.3724<82.2650`，直接构成该 toy 的零质量可行 witness，因此**没有正下界**。这是有限 nuisance-grid hull 与数值可行 witness，不是连续参数域的全局证明；不得把 `.001` 当物理置信下限。source SHA-256 为 **4/4**、artifact SHA-256 为 **7/7** 匹配；新回归 **9 passed**，脚本 `py_compile` 通过。

文字流程：`candidate-blind E-chain -> independently establish fixed known R + matrix-normal/separable Sigma + fixed support -> unregularized Hotelling-F mean ellipsoid -> ordered PP/A4P model profile -> continuous global mass envelope -> independent review`。本轮只完成公式 reducer、有限样本网格负控和图文传播；未完成的是连续域全局 profile 证书、E-chain 中矩阵正态/`R` 假设的独立 receipt，以及现有 shrinkage/local-fit 流程与 exact ellipsoid 的一致性验证。若任何 exact 条件无独立证据，退回 nested calibration，不授予 D04 reference pass。新 D04 tests **9 passed**，最终 PR #6 全量 CPU suite **737 passed in 99.25 s**，`py_compile` 与 `git diff --check` 通过；全套回归只验证软件，不是 physical reference calibration。Optimize 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-11-30 PR #6 回归收口

本轮 D06 数值误差修正与 Wilson C moment 一致性/同路径 U2、F 覆盖账本修改后，D06/C/F 定向 CPU suite **32 passed**，PR #6 全仓 `tests` **728 passed in 101.50 s**；相关诊断包的源哈希和 artifact 哈希均逐项匹配，`py_compile` 与 `git diff --check` 通过。D06 boundary-null 仍由 v2 文本表记录；C 新增 `ABSTAIN_PROJECTED_MOMENT_INCONSISTENT` 与完整六事件 `6/0/0/6` 弃权行，见 Wilson TODO 和 C v3 报告。以上是 CPU/source 算术校验，不是 D04/D06 物理证据、数值误差 receipt 或真实链 coverage。Optimize 两个对比（trainable-W vs same-budget SLSQP 与 degree-4 Chebyshev）、bounded block-risk estimand 及 `physical_score=null` 状态不变；下一步等待 candidate-blind E-reference、逐臂 numerical-error receipt、paired macroblock/gap/TV 与真实 cost 数据，再作独立 review，sealed data closed。

### 2026-11-30 D04 零质量可行见证复核

在不替换 D04 reference fitter 或扩大 synthetic scan 的前提下，`d04_hotelling_known_r_diagnostic.py` 现把一个 `m0=0` 边界候选显式保存为 excited mass、8 个线性振幅和直接重算的 `HotellingRegion.statistic`，并与原 profiled `Q` 交叉核对。新图文包 [`d04_hotelling_known_r_20261130_v5/README.md`](d04_hotelling_known_r_20261130_v5/README.md) 与图 [`hotelling_coverage_and_mass_profile.png`](d04_hotelling_known_r_20261130_v5/hotelling_coverage_and_mass_profile.png) 显示：该 toy 的 `m1=0.302962963`、`Q=31.37239521`，低于 `82.26503678` cutoff；因此只要该显式数值点确实在 ellipsoid 内，且参数域约束为 `m0>=0`，其质量投影下界就是 `0`，无需全域搜索即可排除任何正下界。

这并没有完成连续置信集：见证是 binary64 复算而非 directed-rounding 证书，完整 `m0/m1` 接受集合和上端点仍未认证。它只收束这个 synthetic toy 的下端点，不能替物理 E-chain 的 `R/Matrix-Normal` 收据或 candidate-blind reference pass。新定向回归 **10 passed in 1.46 s**；source hashes **4/4**、artifact hashes **7/7** 复核相符，`py_compile` 与 `git diff --check` 通过。文字流：`固定候选 (m0=0,m1,beta) -> 直接重算 Q -> Q<=cutoff? -> toy 的下界=0；否则保留未识别 -> 上端点/全局集合另行认证`。物理数据分母不变，D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-11-30 新增 `16^4, beta=6.0` 文献元数据线索；D04 raw gate 仍未闭合

公开目录查询曾对精确 QCDml `size=16/16/16/16` 返回空列表；本轮补查到一篇论文报告 quenched standard isotropic plaquette、`beta=6.0`、periodic `16^4`，gauge-field 保存间隔 500 sweeps，并测了 O(a)-improved valence `kappa={0.1200,0.1300,0.1340,0.1380}` ([arXiv:0806.3554](https://arxiv.org/abs/0806.3554), Table 2 and §II.2)。这是 ensemble metadata 线索，不能填入本合同的 `kappa=0.14` candidate-blind E-chain：搜索到的论文页没有逐配置 gauge/correlator bytes、IDs、hashes，也没有合同所需的 PP-even/A4P-odd 同快照输入或 E-chain dependence receipt。JLDG 当前列出的七个数据集也没有显示匹配的 quenched `16^4, beta=6.0` raw package ([JLDG catalog](https://www.jldg.org/ildg-data/index.html))。

文字流：`三类公开 lead（JLDG catalog / DESY shared-data 页面 / arXiv metadata）-> 一个同几何纯规范文献候选，但价夸克 kappa 不符 -> raw per-config package/ID/hash 未找到 -> D04 source gate=1/0/0/1 -> 不消费物理 bytes，不生成 reference`。这是有限范围的公开页面筛查，不宣称全球无该 ensemble。Optimize D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 D04 跨任务候选排除：OSU-Q60a 不是 S16T16 E-reference

本轮 Wilson F-lane 找到的 `OSU-Q60a` 只增加一个 `N_t=32` 的 gauge-ensemble metadata lead：[Chiu & Hsieh](https://arxiv.org/abs/hep-lat/0305016) §2 给出 quenched Wilson gauge、`β=6.0`、`16^3×32`，并说明从旧 Gauge Connection 读取首批 100 个；Kilcup 等原论文 [hep-lat/9609006](https://arxiv.org/abs/hep-lat/9609006) 列出 quenched `β=6.00,16^3×32,221` 配置的 producer metadata，但并未写 `OSU-Q60a` 标签或 Wilson gauge action，也没有逐配置 ID/hash 证明与后来存档逐字节一致。

Optimize D04 的 frozen reference 仍要求与 Pion 共用目标几何/valence 契约的 `S16T16` (`16^3×16`)、Wilson valence `κ=0.14`、同一 immutable candidate-blind E snapshot 上的 PP-even 与 local A4P-odd configuration-level correlators及独立依赖 receipts。`16^3×32` 既不是该 target geometry；OSU 文献提供的 `B_K`/overlap-domain-wall/staggered summary 也不是所需的 Wilson `κ=0.14` PP/A4P arrays。它不能充当 D04 reference，也不改变 D06 三臂 paired results 或 D11 SU(3) link provenance 的独立数据门；任何将 Nt32 改作 target 都必须重新定义任务估计量，不得在现合同里悄然代入。

文字诊断：`Wilson F metadata lead (OSU-Q60a, 16^3x32) -> compare with D04 contract (S16T16, 16^3x16, Wilson kappa=0.14 PP/A4P E-chain) -> geometry/observable/source-byte mismatch -> do not reuse -> D04 source gate=1/0/0/1; D04/D06/D11 stay NOT_READY/UNCERTIFIED`。后续仍只接受 immutable source bytes、per-config IDs/checksums、实际目标 correlators、candidate-blind split 与独立 gap/TV/coverage receipts；没有这些证据前不产生 E-reference、不读 sealed split，`physical_score=null`。

### 2026-12-01 新增 Bali–Schilling 16⁴ 势表线索：可作 Wilson F 文献对照，不能作 D04

[Bali & Schilling, Phys. Rev. D 46, 2636 (1992)](https://doi.org/10.1103/PhysRevD.46.2636) 报告标准 Wilson 纯 SU(3) 规范作用量下的 `β=6.0, 16⁴` 数据；表 I 列 1,000 次热化 sweep、36,000 总 sweep 与 140 次测量。附录表 IV 给 on-axis `aV(2)=0.5962(27)`、`aV(3)=0.6978(32)` 及对应基态 overlap。由其两点得到候选 `a²F(R_mid=2.5)=aV(3)-aV(2)=0.1016`；若括号误差被暂按边际标准误处理，未知相关性下差值标准误的三角不等式上限为 `0.0027+0.0032=0.0059`。进一步把该数当成真实标准差上界并套单侧 Cantelli 95% 形式，会得到条件性下端 `0.1016-sqrt(19)*0.0059≈0.0759>0`。这只是可复算的 plug-in sanity screen：论文给的是估计误差而非经验证的方差上界，也未提供两 R 点的原始共同样本协方差、逐配置 IDs/checksums、raw loops 或 matched `N_t=32` `16³×32` 污染支路；其 `32⁴` 对照还改变了空间体积。故这个条件数值**不能**填入 F 的 certified reference-force lower bound，也不能改变 Wilson F gate。

该论文是纯规范 Wilson-loop/静态势研究，没有 valence `κ=0.14` 的 configuration-level `PP-even/A4P-odd` correlators、candidate-blind E split 或 E-chain dependence receipts，因而与 D04 的目标观测量和 source contract 不符。文献审计不增加 Optimize 的 E-reference denominator，也不改变 D06/D11 的真实 paired-solver 与 SU(3) provenance gates。

文字流：`Bali–Schilling β6/16⁴ table -> Δ(aV)=0.1016 -> covariance 未知，仅能条件性 plug-in screen -> 无原始 IDs/bytes 与 certified variance bound -> 可列作 F literature comparator，不是 D04 E-reference -> D04/D06/D11 仍 NOT_READY/UNCERTIFIED`。

### 2026-12-01 D04 synthetic `m0=0` witness 的 interval-Q 算术界

继续收紧前一版 Known-R toy 的数值边界：新增 [`hotelling_statistic_interval`](d04_matrix_normal_hotelling.py)，把 `HotellingRegion` 中保存的 binary64 `mean`、`feature_scatter`、`gls_information` 与 cutoff 逐项视作精确 dyadic rationals，以局部 80 dps `mpmath.iv` 区间矩阵求逆和二次型；当前两态 PP-even/A4P-odd 模型的 `m0=0` 候选均值也用局部 80 dps interval exponential 直接构造，振幅和 `m1` 按其记录的 binary64 参数值解释。新版本图文包 [`d04_hotelling_known_r_20261201_v6/README.md`](d04_hotelling_known_r_20261201_v6/README.md) 及[图](d04_hotelling_known_r_20261201_v6/hotelling_coverage_and_mass_profile.png)在原有限网格 profile 上标出 `Q` 区间和到**存储 cutoff**的正余量；全精度报告见下方文字流与 summary artifact，toy 在 `m0≥0` 域相对已存 cutoff 确有零质量候选。

文字流程：`记录的 m1/β binary64 -> 精确 dyadic 参数 + interval exponentials -> interval model mean -> interval inverse(S) 与 Q -> cutoff−Q 下界 > 0 -> toy lower projection includes m0=0`。全程 80 dps 后得到 `Q∈[31.37239521037257655,31.37239521037257656]`（interval width upper `8.2e−77`）、cutoff-minus-Q 下界 `50.89264157238005`。该证书解决的是固定候选对当前存储二次型/cutoff 的舍入判定；它没有认证 SciPy 的连续 F-quantile 误差、已知 `R`/matrix-normal 假设、整个接受集或连续 `m0` 上端点。因此不构成 D04 的 reference pass，仍不能代替独立 E-chain 或全局质量投影。项目依赖新增 pin `mpmath==1.4.1`；官方文档把 `iv` 定义为闭区间并说明区间矩阵线性代数支持 rigorous error tracking，同时也明确 interval 支持仍属 experimental，所以合同把本方法用途限制在已测试的单点 Q 计算，未外推成一般优化证书。

专项 `tests/test_optimize_d04_hotelling.py` **11 passed**；诊断源 hashes **5/5**、报告 artifact hashes **7/7** 均匹配，`py_compile` 与 `git diff --check` 通过。coverage/profile 的数据仍是同一 synthetic 生成器；没有打开生产/封存输入，也没有产生 E-reference。D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；下一步如继续做 CPU 方法工作，应先给出 exact F-quantile 的有界算法，再评估连续 profile 的全局上端点证书，不能把此次点证书扩大解释。

### 2026-12-01 D04 odd-df exact F-cutoff interval 与双侧判定

补齐上节明确留下的 F-quantile 舍入边界。对于 odd `d` 与 odd `nu=n-d`，令 `x=d F/(d F+nu)`，则 `F` CDF 为 `I_x(d/2,nu/2)`，Hotelling cutoff 可化为 `(n-1)x/(1-x)`。当前 D04 toy 是 `d=27, nu=37`；置 `x=sin²(theta)` 后，beta integrand 变成 `2 sin(theta)^26 cos(theta)^36`，可用 exact-rational finite Fourier series 积分；再以 mpmath interval `atan2/sqrt/sin/pi` 和单调区间二分包住 CDF 根。程序仅在区间整体落入同一 binary64 rounding cell 时报告 correctly-rounded 值；对非 odd 自由度输入明确不声称此证书。

新的图文包为 [`d04_hotelling_known_r_20261201_v7/README.md`](d04_hotelling_known_r_20261201_v7/README.md) 与[诊断图](d04_hotelling_known_r_20261201_v7/hotelling_coverage_and_mass_profile.png)。在确切存储的 binary64 `alpha=0.05` 下，F quantile 包络约为 `[1.7894217289605220189461, 1.7894217289605220189462]`，correctly-rounded binary64 为 `1.789421728960522`；Hotelling cutoff 的区间宽上界 `2.19e-52`，correctly-rounded 值 `82.26503678275265`。旧 v6 的普通 SciPy `ppf` 路径把 cutoff 存成 `82.26503678275263`；当前 odd-df helper 改为储存区间证书确定的 binary64 cutoff。toy `m0=0` 见证的 `Q` outward upper 为 `31.372395210372577`，它低于精确 cutoff enclosure，双侧规则判为 `CERTIFIED_COMPATIBLE_WITH_EXACT_CUTOFF`；`cutoff-Q` outward lower 为 `50.892641572380064`。图右将 exact-cutoff decision、Q 和余量标在有限 mass profile 上；该点仍只证明 synthetic toy 的下投影包含零质量。

`tests/test_optimize_d04_hotelling.py` **13 passed**，另 `py_compile`、`git diff --check` 通过；报告 source hashes **5/5**、artifact hashes **7/7** 均匹配。这里是 exact-alpha 的数值 cutoff 和固定候选兼容性证书，前提仍是已知 `R`、matrix-normal、固定特征支持及未正则化满秩散布；没有确认这些条件适用于实际 E-chain，也没有生成连续质量上端点/全接受集证明、candidate-blind E-reference 或 reference pass。Optimize D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。下一项 CPU 边界应针对连续 mass/nuisance profile 做区间分盒残差下界，并在近简并时 fail-closed；不要重复本 cutoff/seed 计算或把有限网格 hull 当全局范围。

### 2026-12-01 D06 decision-only IUT 接入 immutable snapshot reader

此前 IUT reducer 与 synthetic 校准已实现，但 IUT 尚未进入 D06 实际的 immutable-snapshot reader/evidence-adapter 路径。本轮将其作为显式独立模式 `decision_mode="iut"` 接入 [`source_reader.py`](source_reader.py) 与 [`evidence_adapter.py`](evidence_adapter.py)，默认仍是三事件 simultaneous route；两者不互相覆盖，也不合并 estimand。IUT 只给出“bounded trainable-W risk 为正且相对 same-budget SLSQP 与 degree-4 Chebyshev 两项都超过 `r_star=10/9`”的 joint pass/abstain，不生成风险区间或比值区间。

IUT 模式沿用三个 route 对同一 immutable `score_matrix` bytes 的读取，并继续核对相同 block IDs、每臂分数、失败掩码、gap/TV/burn-in 与 receipt 分母。它另外要求一份独立 captured numerical-error receipt，schema `optimize-bounded-risk-numerical-error-receipt-v1`，绑定 score-matrix SHA-256、三个 route 的 score-map SHA-256、当前 reader、`bounded_block_risk.py` 评分函数与 `bounded_block_risk_iut.py` reducer 的源 hash、共同 review receipt，并给出覆盖**每个 arm、每个 paired macroblock score** 的 `epsilon_num`。IUT contrast LCB 再扣 `(1+r_star)*epsilon_num` 及现有 binary64 contrast/reduction margin；缺收据、错绑 source、不能覆盖全部分数或误差过大时均弃权。evidence adapter 还要求 snapshot reader 实际产生并传入一份通过的 joint decision，核对其双对照结果、分母、gap/TV/alpha、误差界与收据 hash；直接调用 adapter 而没有 reader pass 结果会 fail-closed。该检查约束意外绕过 reader 的调用路径，但仍不构成对外部声明或运行时数据的密码学认证。证据适配器为该模式使用独立 `IUT` family metadata 与单个固定-null-component alpha，不改变 F3 同时区间模式的 alpha 分配。

CPU snapshot-reader integration test 使用 2,000 个 paired blocks、一个显式失败 arm（仍以 loss 1 进入原分母）；P/V/F/A 为 paired blocks `2000/2000/0/0`、assigned arm runs `6000/5999/1/0`、三条 route source files `33/33/0/0`、数值误差 receipt `1/1/0/0`。source matrix 与路线 receipts 为 synthetic fixtures。pass case 的两项 IUT LCB 为 SLSQP `0.0598009`、Chebyshev `0.109751`，reader 进入 `DRAFT_PENDING_TASK_VALIDATION`；将声明误差界增至 `epsilon_num=0.2` 后 LCB 分别降为 `−0.362421`、`−0.312471` 并弃权。错误 score-matrix 绑定、缺少数值误差 receipt 与绕过 snapshot reader 的直接 adapter 调用也均 fail-closed。对应的 evidence-adapter、snapshot-reader、bounded-risk Markov 与 IUT 聚焦回归 **85 passed**，`git diff --check` 通过。文字流程：`同一 raw q snapshot -> 三臂 bounded scores/失败=1 -> route IDs 与 receipts 对齐 -> 数值误差 receipt 绑定 matrix/maps/reader/score function/IUT reducer/review 并纳入每条 route 的 evidence hash -> 两个 contrast 各用 alpha=0.05-TV + 一次 path-level TV -> joint IUT pass/abstain -> metadata gate 最多 draft`。

这里的 snapshot/hash/字段检查只证明数据与声明的代码身份绑定，**不证明** `epsilon_num` 真实覆盖浮点误差；`review_receipt` 的独立性与 scope 仍须人工核验，且运行时/BLAS 数值误差分析也仍需纳入该独立 receipt。测试里的数值误差界和 receipts 全是构造输入，生产 paired q、实际 `gamma_ps`/TV、全成本、candidate-blind reference 与授权仍为空；不能把 synthetic pass 升级成 production result。故 D06 的 IUT 软件接线完成，但 Optimize D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed，TODO 保留。后续执行者应先按上述 schema 产生并独立审阅真实误差 receipt；任一数据或依赖凭据缺失则保留 abstain，并继续同时保留 `simultaneous` 区间路线供数值区间报告。

### 2026-12-01 D04 continuous mass profile 的局部 interval-box 排除试验

新增 [`d04_continuous_profile_interval.py`](d04_continuous_profile_interval.py)、[`d04_continuous_profile_box_diagnostic.py`](d04_continuous_profile_box_diagnostic.py) 与[图文包](d04_continuous_profile_box_20261201_v1/README.md)。对同一 `n=64,d=27` known-`R` synthetic Hotelling region，固定 Cholesky-derived transform 后以 `mpmath.iv` 包住 `27×8` 周期指数设计；用 interval Gram inverse 给中心子空间最小奇异值/残差下界，用设计扰动与 projector perturbation 界覆盖盒内全部 nuisance 振幅，再以 `B S Bᵀ−I` 的 Frobenius 区间控制 transformed metric 和误差，最后与 outward exact-F cutoff 上界比较。质量盒中心为 `(m0,m1)=(.60,.90)`，两轴同宽扫描 `.01,.003,.001`：前两格的保守 `Q` 下界为 `0`、不能排除；宽 `.001` 的单一小盒 `m0∈[.5995,.6005]`,`m1∈[.8995,.9005]` 得 `Q_lower=106.020794403 > cutoff_upper=82.265036783`，故该矩形在当前存储 ellipsoid 外。

![连续质量局部盒界和全域未决区域](d04_continuous_profile_box_20261201_v1/continuous_profile_box_pilot.png)

文字流：`连续 (m0,m1) 矩形 -> interval exp 设计 -> fixed-transform metric/projector 扰动界 -> profile Q 下界 -> exact-cutoff 上界 -> 一个小盒排除；较大盒保留 unresolved`。这不是全局 mass upper endpoint：这里只排除了 `m0≈.60,m1≈.90` 的局部矩形，没有覆盖所有 `m1∈[m0+.08,1.8]`，也没有穷尽整个 `m0∈[0,.8]` 三角可行域。图右把 `.001–.4005` 的旧 finite-grid hull 与该单个局部排除格分开展示，不能把红色窄片外推成整个高质量尾部均不可行；`m0=0` 的旧 interval witness 仍让本 toy 的下投影恰为零。报告将 global mass-domain boxes 记为 planned 未完成、abstained=1，profile 状态保持 `LOCAL_CELL_EXCLUSION_ONLY_CONTINUOUS_UPPER_ENDPOINT_UNRESOLVED`。

`tests/test_optimize_d04_continuous_profile_boxes.py` **2 passed in 1.82 s**，检查局部 `Q_lower` 不超过中心直接 profile statistic、窄盒被排除而较宽盒 fail-closed、source/artifact hashes；`py_compile`、`git diff --check` 通过，source hashes **5/5**、artifact hashes **6/6** 匹配。该 arithmetic pilot 只依赖 interval library 对闭区间运算的语义；已知 `R`、matrix-normal、固定支持和模型假设仍是条件前提。没有 E-chain reference、candidate-blind 数据或物理置信区间。下一 CPU 步是改善包络紧度后对完整有序质量三角域做带节点预算的 branch-and-bound，并逐盒记录 excluded/retained/unresolved 与完整 denominator；若到上限仍有一个可行 unresolved box，就不得报告全局上端点。D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 D04 equal-rank projector gap 收紧与高质量尾域粗覆盖止损

在不改变旧默认值和历史 v1 产物的前提下，给 [`d04_continuous_profile_interval.py`](d04_continuous_profile_interval.py) 增加显式 opt-in `projector_gap_mode="equal_rank_wedin_1x"`。若中心 whitened design 是 `A0`，盒内 design `A=A0+E`，已认证 `||E||₂≤||E||F≤δ` 与 `σmin(A0)≥σ0`，则 Weyl 给出 `σmin(A)≥σ0−δ`。因此

```text
||(I-P0) P_A||2 <= ||(I-P0) A||2 / sigma_min(A)
                <= ||E||2 / (sigma0-delta)
                <= delta / (sigma0-delta).
```

`A` 和 `A0` 均为 8 列满秩设计；同维子空间的两个正交投影差的谱范数等于最大主角正弦，所以该 directed-gap 界可直接控制 `||P_A-P0||₂`。旧的 `2δ/(σ0−δ)` 模式仍为默认，保持之前结果可复现。

同一 `(m0,m1)=(.60,.90)` 合成区域的六宽度比较见[图文与逐盒 CSV](d04_continuous_profile_gap_bound_20261201_v2/README.md)。旧模式只排除宽度 `.001` 盒，`Q_lower=106.020794403`；新界把局部可排除宽度推到 `.0015`，`Q_lower=660.230388924 > cutoff_upper=82.265036783`。新旧界在 `.003`、`.0025`、`.002` 均不能排除；不能把局部盒的功效外推至别处。

另对旧有限网格尾部外侧 `[m0=.4005,.8] × [m1=.4805,1.8]` 做 `0.1` 粗分盒，完全落在次序边界 `m1<m0+.08` 以下的盒才跳过；实际生成 **49 个** interval rectangles 并逐一保存于 `coarse_tail_boxes.csv` 与[粗网格图](d04_continuous_profile_gap_bound_20261201_v2/coarse_tail_grid.png)。结果是 `49/49` 都 unresolved、`0` excluded，所有新界 `Q_lower=0`；因此粗网格 P/V/F/A=`49/0/0/49`，不是 49 个接受点，而是 49 个尚不能判定的盒。局部新旧模式调用为 `12/12/0/0`。全局连续覆盖分母仍 `1/0/0/1`，continuous upper endpoint unresolved。

定向 [`tests/test_optimize_d04_continuous_profile_gap_bound.py`](../../tests/test_optimize_d04_continuous_profile_gap_bound.py) **3 passed**，与旧盒测试合计 **5 passed**；另 `py_compile`、source hashes **5/5**、artifact hashes **8/8**、`git diff --check` 通过。此结果改进的是同一 synthetic known-`R` Hotelling 区域上的算术下界，仍依赖 matrix-normal、known-`R`、模型与支持域假设；不产生 E-reference 或物理置信区间。

**下一步执行规则：**先优化盒内 `delta` 与 residual 下界，再在全有序质量域执行节点预算明确的 adaptive branch-and-bound；优先切分导致 `Q_lower=0` 的最大扰动维度。每个节点须落盘 parent/children、区间界、disposition 和哈希；到预算上限时完整列 unresolved 盒数与面积，不得把它们记作 excluded/accepted。粗网格已显示直接 `0.1` cover 没有分辨力，不要重复该网格。任何有限子域结果仍为 conditional development; D04/D06/D11=`NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-01 D04 Taylor-tangent 包络、预条件与全域预算 B&B

在旧默认和已存诊断之外，`d04_continuous_profile_interval.py` 新增 opt-in `taylor_tangent_wedin_1x`：中心质量处的一阶设计导数用 interval-matrix Frobenius 范数包住，盒内二阶导数给 Taylor remainder；全设计扰动用 `min(interval-entry bound, Taylor bound)` 控制 Weyl 分母，中心投影正交补中的一阶导数控制 projector numerator。半宽向外扩一个 binary64 ULP，中心 real-exponential 与 binary64 design 的差单独计入。旧 `legacy_symmetric_2x` 默认未改。

新 runner [`d04_continuous_profile_taylor_diagnostic.py`](d04_continuous_profile_taylor_diagnostic.py) 覆盖完整闭三角域 `m0∈[0,.8]`, `m1∈[0,1.8]`, `m1≥m0+.08`；每个盒都用 directed interval 下界与存储 exact-F cutoff 上界比较。封闭子盒在分割面重叠；零面积对角盒只有在相邻闭可行盒承接公共边界时才跳过。v1 预算 240 的节点树完整覆盖可行面积 `1.056`（分区误差 `2.22e-16`），但 240/240 个盒的 `Q_lower=0`，158 个叶盒全 unresolved；该版本作为阴性诊断保留，表明单靠按 `m0`/面积优先的遍历没有产生有效排除。

v2 只调整排程：先取最大 `m0` 上端，再按可行多边形质心处的直接 profile `Q`、最后按面积排序；点 `Q` **仅决定计算顺序，不参与 interval disposition**。在 300-node cap 下因二叉切分必须同时评估两个子盒，实际执行 299 个节点：80 盒排除、108 个未决叶盒、0 计算错误；节点 P/V/F/A=`300/299/0/0`，预算余 1。排除面积 `0.009375`（总可行域 **0.8878%**），未决面积 `1.046625`（**99.1122%**），面积分割误差为 0。图文与逐节点/叶盒 CSV 见[报告](d04_continuous_profile_taylor_20261201_v2/README.md)、[覆盖图](d04_continuous_profile_taylor_20261201_v2/taylor_bnb_coverage.png)；v1 与 v2 都保存 protocol、完整 source snapshot、source hashes 和 artifact hashes。

![D04 全域预算 B&B：绿色为 interval 证书排除，黄色仍未决](d04_continuous_profile_taylor_20261201_v2/taylor_bnb_coverage.png)

文字流：`闭三角域 -> 根矩形分割 -> Taylor/full-perturbation + tangent-projector interval bound -> Q_lower > cutoff_upper? 是则排除；否则按排程细分 -> 预算用尽后所有 unresolved leaves 仍覆盖余域`。右图按 `m0` 分条汇总：仅最高质量条带出现非零排除面积，低质量域以及最高质量条带的大部分面积仍黄色；绿色盒表示相对当前 synthetic Hotelling ellipsoid 的条件排除，**不是**物理数据置信区间或参考通过。

全域质量上端点依旧未认证：`m0=.8` 边缘仍有 unresolved 可行盒，全局 profile gate P/V/F/A=`1/0/0/1`；`m0=0` 的旧 interval witness 继续说明此 toy 没有正下界。D04 known-`R`/matrix-normal premise、独立 E-chain `R` 与覆盖校准未变，故 D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

v3/v4 检验了两个残差下界备选项。固定中心正交补的粗系数界用 `||c||≤||Aᵀy||/σmin(A)^2`，在 v3 的 188 个终端叶盒中没有一次超过 projector-rotation 下界；v3 的覆盖完全与 v2 相同。随后 v4 对法方程 `G=AᵀA,b=Aᵀy` 使用扰动方程

```text
c-c0 = G0^-1 [(b-b0) - (G-G0)c]
q = ||G0^-1|| ||G-G0|| < 1
```

若 `q<1`，可得中心系数球半径，再直接包住 `y-Ac`。同预算 v4 覆盖也未变：299 nodes、80 excluded、excluded area `0.8878%`、108 unresolved；106 个通过全秩门的节点中 `q=30.94–90.96`，**0/106 收缩**，其余 193 个节点未能先证全秩。两个备选都保留为可复核负结果，但当前不构成 tightening；证书瓶颈在 Weyl 全秩扰动/条件数。

从该诊断转向 per-box center-unit column balancing。令 `D_j=1/||A0[:,j]||₂`，对每盒的全设计、导数与 remainder 都右乘固定正对角 `D`；精确模型满足 `col(A D)=col(A)`，所以 profile 不变，`D` 的 binary64 值被作为精确 dyadic interval 输入，缩放造成的中心浮点错配也纳入中心 mismatch。局部 `0.001×0.001` 盒 `(0.4,0.401)×(1.7,1.701)` 的诊断 `Q_lower` 从 `749.54` 增至 `2009.76`，projector-gap 上界从 `0.06502` 降至 `0.003656`；同一盒 3×3 直接 profile 网格都高于两种认证下界。此局部比较见 runner / regression test，不代表全域或物理结论。

相同 8×12 根网格、45 dps、center-unit scaling 与高 `m0`/point-`Q` 排程的预算曲线如下；`point Q` 只影响排程，排除只由 interval bound 判定。每版报告都保存 protocol、逐节点/叶盒 CSV、图、source snapshot/hash、artifact hash。

| 节点评估上限 | 实际评估 | 排除面积占可行域 | 未决面积占可行域 | 最大未决盒 `m0_hi` | 图文与原始叶盒 |
|---:|---:|---:|---:|---:|---|
| 300 | 299 | 2.0508% | 97.9492% | 0.7875 | [v5](d04_continuous_profile_taylor_20261201_v5/README.md) |
| 600 | 599 | 4.8295% | 95.1705% | 0.75 | [v6](d04_continuous_profile_taylor_20261201_v6/README.md) |
| 900 | 900 | 8.4872% | 91.5128% | 0.725 | [v7](d04_continuous_profile_taylor_20261201_v7/README.md) |
| 1200 | 1200 | 11.1165% | 88.8835% | 0.7000000000000001 | [v8](d04_continuous_profile_taylor_20261201_v8/README.md) |
| 1500 | 1499 | 14.0782% | 85.9218% | 0.6625000000000001 | [v9](d04_continuous_profile_taylor_20261201_v9/README.md) |
| 1800 | 1799 | 18.5162% | 81.4838% | 0.6250000000000001 | [v10](d04_continuous_profile_taylor_20261201_v10/README.md) |
| 2100 | 2099 | 21.4822% | 78.5178% | 0.6000000000000001 | [v11b](d04_continuous_profile_taylor_20261201_v11b/README.md) |
| 2400 | 2400 | 24.6049% | 75.3951% | 0.5625 | [v12](d04_continuous_profile_taylor_20261201_v12/README.md) |
| 2700 | 2700 | 27.4192% | 72.5808% | 0.5375000000000001 | [v13](d04_continuous_profile_taylor_20261201_v13/README.md) |
| 3000 | 2999 | 30.3149% | 69.6851% | 0.5125 | [v14](d04_continuous_profile_taylor_20261201_v14/README.md) |
| 3300 | 3299 | 32.7529% | 67.2471% | 0.49375 | [v15](d04_continuous_profile_taylor_20261201_v15/README.md) |
| 3600 | 3599 | 35.4574% | 64.5426% | 0.475 | [v16](d04_continuous_profile_taylor_20261201_v16/README.md) |
| 3900 | 3899 | 36.2530% | 63.7470% | 0.45625000000000004 | [v17](d04_continuous_profile_taylor_20261201_v17/README.md) |
| 4200 | 4200 | 38.3845% | 61.6155% | 0.45 | [v18](d04_continuous_profile_taylor_20261201_v18/README.md) |
| 4500 | 4499 | 39.1267% | 60.8733% | 0.4375 | [v19](d04_continuous_profile_taylor_20261201_v19/README.md) |
| 4800 | 4799 | 39.3241% | 60.6759% | 0.428125 | [v20](d04_continuous_profile_taylor_20261201_v20/README.md) |
| 5100 | 5100 | 41.1724% | 58.8276% | 0.425 | [v21](d04_continuous_profile_taylor_20261201_v21/README.md) |
| 5400 | 5399 | 41.3504% | 58.6496% | 0.41875 | [v22](d04_continuous_profile_taylor_20261201_v22/README.md) |
| 5700 | 5700 | 41.9789% | 58.0211% | 0.4125 | [v23](d04_continuous_profile_taylor_20261201_v23/README.md) |

v8、v9、v10 的 terminal leaf P/V/F/A 分别为 `617/522/0/95`、`760/683/0/77`、`905/836/0/69`；节点分母分别 `1200/1200/0/0`、`1500/1499/0/0`、`1800/1799/0/0`，可行面积 `1.056` 的分区误差均为 0。v9 相比 v8 多排除 `2.9617` 个百分点，最高未决 `m0_hi` 从 `.7000` 降至 `.6625`；v10 相比 v9 多排除 `4.4380` 个百分点，最高未决 `m0_hi` 再降至 `.6250`。两档单次运行在本机均约 9 分钟。所有 v3–v10 的 source snapshot hashes 均 `6/6`、artifact hashes 均 `13/13` 匹配；生成图经目视确认，高质量外侧的绿色排除区随预算推进，黄色 unresolved 区完整保留。

在 2100/2400/2700/3000/3300/3600/3900/4200/4500/4800 十档中，terminal leaf P/V/F/A 分别为 `1053/968/0/85`、`1197/1130/0/67`、`1340/1264/0/76`、`1484/1423/0/61`、`1629/1543/0/86`、`1775/1706/0/69`、`1921/1863/0/58`、`2070/1978/0/92`、`2215/2137/0/78`、`2361/2291/0/70`；实际 node evaluations 为 `2099/2400/2700/2999/3299/3599/3899/4200/4499/4799`，因二叉分割在 2100、3000、3300、3600、3900、4500 与 4800 档比 cap 少评估一个节点；可行面积分区误差为 `0/0/0/0/0/0/2.22e−16/2.22e−16/0/2.22e−16`。对应 wall time 为 `643.59/742.49/829.46/918.30/1004.96/1099.76/1186.93/1292.87/1375.00/1595.44 s`。v10→2100、2100→2400、2400→2700、2700→3000、3000→3300、3300→3600、3600→3900、3900→4200、4200→4500、4500→4800 的 excluded-area 增益分别为 `2.9659/3.1228/2.8143/2.8957/2.4381/2.7044/0.7957/2.1314/0.7422/0.1974` 个百分点，最高未决 `m0_hi` 分别下降 `.025/.0375/.025/.025/.01875/.01875/.01875/.00625/.0125/.009375`。4500→4800 同时满足面积增益 `<1.0` 个百分点和边界下降 `<0.01`，是第一档联合低收益；4200→4500 边界下降 `.0125` 未过第二阈值，故仍按规则启动 5100 档。2100 档预期目录 `v11` 已存在且未被覆盖，本批仍将结果隔离在 `v11b`。v13–v20 source snapshot hashes 均 **6/6**、artifact hashes 均 **13/13** 匹配；图经目视检查，绿色 certified-outside 区推进至 `m0≈.428125`，其余黄色部分仍明确保留为 unresolved。

**v21 更新（5100 nodes）：**P/V/F/A=`2510/2415/0/95`，5100 次节点评估全部有效，77 个 root rectangle，分区误差 0，wall time `1699.73 s`；excluded/unresolved feasible-area fraction=`41.1724%/58.8276%`，最高未决 `m0_hi=.425`。相对 v20，排除面积增加 `1.8483` 个百分点，最高未决边界下降 `.003125`；source hashes **6/6**、artifact hashes **13/13** 匹配，图经目视检查。因面积增益仍 `≥1.0` 个百分点，v20→v21 不满足联合低收益规则。

**v22 更新（5400-node budget）：**P/V/F/A=`2657/2565/0/92`，5399 次评估均有效，预算余 1；77 个 root rectangles，分区绝对误差 `2.22e−16`，wall time `2065.33 s`。排除/未决面积=`41.3504%/58.6496%`，最高 unresolved `m0_hi=.41875`。相对 v21 的排除增益仅 `0.1781` pp，最高未决边界下降 `.00625`；source hashes **6/6**、artifact hashes **13/13** 匹配，图经目视确认继续完整保留黄色 unresolved leaves。

**v23 更新（5700-node budget）：**node evaluation P/V/F/A=`5700/5700/0/0`；leaf dispositions 共 `2804`，其中 `2748` 排除、`56` 未决。77 个 root rectangles、分区面积误差 0，wall time `1786.21 s`。排除/未决面积=`41.9789%/58.0211%`，最高 unresolved `m0_hi=.4125`。相对 v22，排除面积仅增加 `.6284` pp，最高未决边界下降 `.00625`；source hashes **6/6**、artifact hashes **13/13** 均匹配，覆盖图目视确认黄色未决区域仍保留。

因此，在**这个固定 synthetic Hotelling 区域及给定参数域**上，当前已得单侧连续投影外包 `0≤m0≤0.4125`；仍有 56 个 feasible leaf 未决，所以不能把 `.4125` 称为精确 profile endpoint。`m0=0` 由此前 directed-interval witness 支持。最新覆盖图见[5700-node 图](d04_continuous_profile_taylor_20261201_v23/taylor_bnb_coverage.png)。

全域 exact-profile 分类 gate 仍为 P/V/F/A=`1/0/0/1`，因为仍有 56 个未决盒；上面只报告由完整覆盖推得的单侧 outer bound。该 toy 结果仍条件于 known-`R`、matrix-normal、固定存储 ellipsoid 与两态模型/支持域；没有 E-chain reference、独立依赖审查或物理 coverage receipt。因此 D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**停止规则已触发：**v21→v22 为 `.1781` pp / `.00625`，v22→v23 为 `.6284` pp / `.00625`；两档的 excluded-area gain 均 `<1.0` pp 且 unresolved `m0_hi` 均下降 `<0.01`。按预先冻结的“连续两档联合低收益”规则停止同一 Taylor-tangent B&B 的预算扩容，不启动 v24，也不丢弃这 56 个未决盒。若继续纯 CPU D04 方法工作，需改为独立的界收紧方案并先在固定小盒上与现有 best-of-bounds 做配对比较；不得把继续加节点作为默认路线。candidate-blind E-reference、独立 `R`/依赖来源和有限样本 coverage/review receipts 仍是物理 reference gate，synthetic B&B 不能代替。

### 2026-12-01 D04 固定残差方向 dual-witness 负筛查（合成 CPU）

v23 达到连续两档低收益后，没有继续扩节点，而是在它的 **全部 56 个 unresolved feasible leaves** 上测试另一种残差下界。任取固定非零 `u` 与盒内 design `A`，

```text
||P_perp(A)y|| >= (|u^T y| - ||y|| ||P_A u||) / ||u||
||P_A u|| <= ||A^T u|| / sigma_min(A)
```

以 binary64 中心残差只提出 `u`；接着将其 stored components 固定为 dyadic inputs，用 interval 算术包住 `u^T y`、`A^T u`、`||y||` 与 `sigma_min(A)`。无法证明盒内满秩时，dual 路线弃权，原 box 仍保留。该路线在代码中为 `dual_witness_mode="fixed_center_residual"` 的 opt-in 方法，默认关闭。

新增 [`d04_dual_witness_diagnostic.py`](d04_dual_witness_diagnostic.py) 和[图文报告](d04_dual_witness_unresolved_20261201_v1/README.md)。逐盒 CSV 对齐 v23 的 `source_leaf_id`、box、既有 residual/Q 下界、新 dual 下界和 excluded/abstained 结果；报告含 v23 输入 leaf 文件快照、source/input hashes、图与完整分母。56 个 leaf 中只有 **7** 个证明 dual 路线所需满秩条件，**49** 个弃权；7 个可用盒里没有一个比原 best-of-bounds 更强，新增排除盒数=`0`、新增排除面积=`0/1.056`。图左数出 rank-certified/abstained/stronger/newly-excluded 盒数；图右把原有绿色区域、dual 新增排除面积和仍黄色 unresolved 面积分开。该筛查低于 `1%` feasible-domain 的全域重放实用门槛，故结论为 `NO_GO_FOR_GLOBAL_BNB`，不应把这条路线接入默认评估或启动新全域扫描。

聚焦 `tests/test_optimize_d04_continuous_profile_gap_bound.py` 覆盖公式实现、固定盒内中心/角点 truth containment、opt-in 默认关闭、负控参数拒绝、56 盒分母以及 source/input/artifact hashes。报告的统计/物理范围仍只有固定 synthetic known-`R` Hotelling 区域；它不证明 D04 数据假设、reference、coverage 或生产结果。D04/D06/D11 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

后续 CPU D04 若继续推进，应提出与当前 projector/Taylor/系数稳定性/dual witness 不同的候选界，先在同一 56 盒集上报告每盒改善和新增排除面积；仅当超过该 `1%` 门槛时再申请一次全域重放。不要重复 v23 节点扩容或把单盒改进外推为 global endpoint。

### 2026-12-01 D04 divided-difference 基底与 induced-norm 奇异值界（阴性 CPU 筛查）

继续在 v23 的全部 **56 个 unresolved leaves** 上测试一条与 dual witness 不同的界收紧路线：每个 PP 通道将两态列 `(f(m0), f(m1))` 改写成 `(f(m0), [f(m1)-f(m0)]/(m1-m0))`，对正质量间隔这是精确可逆的基底变换，不改变 profile 子空间；A4P 的第一列另用解析延拓 `f(m0)/m0`，在 `m0=0` 扩张模型空间，故只会降低残差、对排除下界保守。`exprel(z)=(exp(z)-1)/z` 的区间端点界避免近简并质量下直接相减。中心 Gram 逆范数再比较 Frobenius 界与 `sqrt(||G^-1||_1 ||G^-1||_infinity)`，取更小的可证上界。

可复现 runner 为 [`d04_divided_difference_diagnostic.py`](d04_divided_difference_diagnostic.py)，逐盒对照、输入/源代码快照、source/input/artifact SHA256、summary 和图在[报告目录](d04_divided_difference_unresolved_20261201_v2/README.md)。图左显示 rank gate：56 盒中 **1** 盒认证满秩、**55** 盒弃权；图右面积条显示 v23 已排除 `41.9789%`、仍未决 `58.0211%`，新基底新增排除为 **0**。逐盒更强下界 `0/56`，计算失败 `0`，新增排除面积 `0/1.056`，即完整可行域的 `0%`；低于预先冻结的 `1%` 全域重放门槛，状态 `NO_GO_FOR_GLOBAL_BNB`。早期仅使用 Frobenius 奇异值界的 v1 探索目录保留为本地历史快照；可提交、作为当前最终阴性结论引用的是使用 induced-norm 界的 v2。

聚焦 D04 连续 profile 测试包含基底子空间等价与 `m0=0` 扩张检查、奇异值下界不越过直接 SVD、原始基底的中心/盒内点 profile containment、报告分母和哈希完整性；v2 图已目视复核。提交前全仓 CPU 测试 **776 passed in 155.52 s**，`py_compile`、`git diff --check`、source hashes **5/5**、input hashes **2/2**、artifact hashes **12/12** 均通过。此算术诊断仍仅针对固定 synthetic known-`R` Hotelling 区域，不验证 D04 的真实参考、独立依赖、有限样本 coverage 或物理质量端点，故 D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

后续只接受尚未尝试的独立界方案，并先在相同 56 盒集上给出逐盒下界增益、rank-abstention 分母与新增排除面积；若不超过完整域 `1%`，停止该候选而不重放 B&B。已尝试并为阴性的候选包括 projector/Taylor、系数扰动稳定性、固定方向 dual witness、divided-difference 基底及 induced-norm 奇异值界；不得再以这些变体为由启动 v24 或宣称 exact profile endpoint。真实 D04 reference 与依赖/coverage 收据仍需独立来源，CPU toy 不能代替。

### 2026-12-01 D11 假设残差到扩大谱的 exact-rational 标量证书

继续完成 D11 上一节的外向舍入边界，新增 [`d11_spectral_fraction_certificate.py`](d11_spectral_fraction_certificate.py) 与[六情景图文诊断](d11_spectral_fraction_20261201_v1/README.md)。输入 `epsilon` 和 `alpha` 按其存储 binary64 值解释为精确 dyadic rationals；用整数平方根在 192-bit dyadic 网格上包住 `sqrt(1+epsilon)`，此后对 `d=(sqrt(1+epsilon)-1)/2`、`c=4d(1+2d)^3`、Bernstein floor、响应上下界、`H/y` 端点及 sandwich operator norm 全用 `Fraction` 精确传播。最终浮点端点由 Fraction 比较后向外舍入，不依赖 `sqrt`、乘法或 `nextafter` 的正确舍入假设。

解析链为 `||U†U−I||₂≤epsilon → ||U||₂≤sqrt(1+epsilon) → spec(y)⊂[−d,1+d]`；单调 degree-4 Bernstein controls 满足 `b0≥c/(1+c)` 时，在扩大谱区间仍有 `P4(y)≥0` 且 `P4(y)≤1+c(1−b0)`。对 `Gα(y)=1−6α+12αy`，端点给出 `||Gα||₂` 上界，再由次乘性得到 `||Gα²P4(H)Gα²||₂≤||Gα||₂⁴ sup P4`。六个假设 epsilon `0,10⁻²⁰,10⁻⁵,10⁻³,10⁻²,10⁻¹` 的向外 y 区间依次为 `[0,1]`、`[−2.5e−21,1.0000000000000002]`、`[−2.49999375003125e−6,1.0000024999937502]`、`[−2.4993753123048244e−4,1.0002499375312306]`、`[−.0024937810560445137,1.0024937810560446]`、`[−.024404424085075777,1.0244044240850758]`；对应 exact-derived b0 binary64 ceilings 为 `0, 1.0000000000000001e−20, 1.000002499862501e−5, .0010002486258914906, .010023633991140838, .10122097389141715`，sandwich norm 向外上界为 `6.553600000000001, 6.553600000000001, 6.553714688670714, 6.56507549966635, 6.668951179570756, 7.760023573266029`。图左直接显示扩大谱端点；图右并列 b0 floor 与 sandwich 上界。该图是公式敏感度屏，不是任何实际 link 的 residual 读数。

新增 10 个测试覆盖 exact dyadic 平方根夹逼、`epsilon=1e−20` 的非零扩张、六情景的 Fraction/float 外包关系、扩展谱网格上 Bernstein 响应的非负/上界抽查、非法 controls 与溢出拒绝、报告 source/input/artifact hashes。定向 **10 passed**，全 PR #6 CPU suite **786 passed in 161.67 s**，source hashes **4/4**、输入 case hash **1/1**、artifact hashes **10/10** 匹配；`py_compile`、`git diff --check` 与图的目视检查均通过。这个更新仅认证“若每条 link 已有真实可审 epsilon 上界，则标量公式传播成立”。仍未认证 epsilon 本身、SU(3) determinant、浮点构造 `H`/Clenshaw 的运算误差、真实 RunSpec 或同预算 optimizer 比较；D11 物理 denominator 仍 `1/0/0/1`，Optimize D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

后续如要继续 D11，只应优先补 operator-level residual / Clenshaw rounding receipt，并对实际 SU(3) source 和 RunSpec 做独立审阅；不得把此条件式标量证书写成 production link certification。D04/D06 的 E-reference 与 paired-solver 缺口仍照各自 source gates 处理。

### 2026-12-01 D11 float32 residual-gate 负控与执行路径修正

理论复核指出 exact stored-link 证书与 `_prepare_hopping_cpu` 原路径使用的 arithmetic dtype 不一致：旧代码先在输入 float32 中算 `U†U`，再提升字段/链接 dtype。用 `diag(float32(0.9995),1,1)`，存储值 exact residual 为 `0.0009997967066759372`，float32 Gram/SVD 得 `0.0009998083114624023`，把 exact cap 送入旧路径会误拒；用 `diag(float32(1.0005),1,1)`，exact residual 为 `0.0010001774845136424`，float32 结果只有 `0.0010001659393310547`，该旧 cap 会误收。现将 CPU consumer 的链接和场先提升到实际执行 dtype，再作残差筛查。两个定向反例验证：第一种 exact cap 接受，第二种旧 float32 cap 被拒。

![D11 exact stored-link residual 到 spectral guard 的上游合成图](d11_link_residual_20261201_v2/link_residual_to_guard.png)

Optimize D11/相关 Wilson 定向集合 **76 passed**；PR #6 全仓 CPU suite **800 passed in 275.72 s**。刷新后的[源码审计 v3](d11_operator_contract_audit_20261201_v3/README.md) 分母为 `11/9/0/2`，明确列出 dtype-before-Gram 为通过、SU(3) source receipt 与 production RunSpec 为弃权。此项修正只消除已复现的 float32 截断歧义，不把普通 float64 Gram/SVD 变成严格向外误差证明；`_prepare_hopping_cpu` 仍未消费带 source identity 的完整 exact receipt。真实路径还需绑定同一不可变数组的 canonical dtype/shape/site/direction 顺序、snapshot bytes、最坏链接及遗漏计数，单独证明 determinant-SU(3)，以及 operator application/Clenshaw rounding。生产 D11 和三臂同 RunSpec 比较仍未开始，物理分母与状态不变。

### 2026-12-01 D11 stored-link 到 exact epsilon 的 synthetic 接口屏

在标量 epsilon 证书前补了一个可供未来生产 reader 调用的入口：[`certify_stored_link_residuals`](d11_spectral_fraction_certificate.py) 接受末两维为 `(3,3)` 的有限实/复浮点数组，把每个分量提升为精确 binary64 dyadic Fraction，以有理算术形成 `R=U†U−I`。用 `||R||₂≤min(||R||F, sqrt(||R||₁||R||∞))` 并将相关模长平方根作 192-bit dyadic 上包，得到全 link batch 的向外 `epsilon`；该 epsilon 可直接输入上一节标量 guard。整数/文本/NaN/错误 shape/扩展精度输入均拒绝。receipt 只认证传入的 stored values，显式回报 `source_bytes_authenticated=false`、`su3_determinant_certified=false`。

可复现[四情景图文包](d11_link_residual_20261201_v2/README.md)显示：identity 与 exact permutation fixture 的 Gram residual 为零；complex shear fixture 的 `epsilon=0.0010010000000000002`，得 `b0≥0.0010012491220159365`、sandwich norm upper `6.565086981864833`；binary64 diagonal-scale fixture 的 exact stored residual cap 为 `0.000999999999999998`，得 `b0≥0.0010002486258914886`、norm upper `6.56507549966635`。complex shear 中 induced 1/∞ bound 明显较 Frobenius 紧。图按三个独立面板给出 epsilon、b0 和 operator norm，完整矩阵、逐链接有理记录、P/V/F/A 与代码/输入哈希保存在报告目录。

新增 link-reader/guard 负控与 exact residual 单测后，D11 定向 **19 passed**，全 PR #6 CPU suite **795 passed in 180.16 s**，报告 source hashes **4/4**、input hash **1/1**、artifact hashes **11/11** 匹配；`py_compile`、`git diff --check` 和图已目视检查。此接口仍没有读取真实 gauge package，不能证明生产 reader 消费的是相同 source bytes、全链接覆盖完整、determinant-SU(3) 或 `H`/Clenshaw 舍入误差。生产 D11 receipt 需要把获准 snapshot、ordered link/site/direction IDs、原始 dtype/shape 与该精确残差输出绑定；此后再独立给 operator application rounding bound，并按同一 RunSpec 做 paired solver/cost 对照。物理分母仍 `1/0/0/1`、`NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 D06 operand-box 到 bounded-score 的条件式 epsilon_num 推导

新增 [`d06_numeric_error_bound.py`](d06_numeric_error_bound.py)，将 IUT 里此前手工声明的 `epsilon_num` 拆成一个可审阅的 CPU 算术映射；图文报告与完整构造输入、源快照和 SHA-256 在[诊断目录](d06_numeric_error_bound_20261201_v1/README.md)。当前 `risk_statistics.py`/`contract.py` 定义 `q=C_theta(t)/(A_theta*f0(t))`，bounded estimand 对每个宏块内 `t=(2,3,4,5)` 取 `ell(q)=min((q−1)^2,1)` 的平均。

若外部已给每个真实 scored operand 的区间 `C∈[C−,C+]`、`A∈[A−,A+]`、`f0∈[f0−,f0+]` 且 `A−,f0−>0`，则精确 dyadic 区间算术取 `D=[A−f0−,A+f0+]`，并从 `C±/D±` 四个端点角得到 q 外包；端点再向 binary64 外舍入。对 `[l,u]`，精确 loss 下界为“含 1 则 0，否则两端 loss 最小值”，上界为“`l≤0` 或 `u≥2` 则 1，否则两端最大值”。四个时间片的 exact loss 区间先在宏块内平均，再与真实运行中保存的 binary64 `bounded_block_scores` 值比较；所有 arm/block 中最大绝对距离向上舍入成共同 `epsilon_num`。另用 `ell` 的全局 2-Lipschitz 常数 2 算 `0.5 Σ_t max(|q−l|,|u−q|)` 加观测到的分数求值误差作独立较松上界；若 exact-image 界超过该值，helper 报内部算术错误。失败优化臂按冻结规则精确打分为 1，仍留在 planned 分母。

合成诊断覆盖 smooth interior、`q≈1`、全在 clipping plateau `q>2`、失败覆盖，以及 `A` 下端点为 0 的拒绝情景。图中 direct `epsilon_num` 依次为 `4.40081e−16`、`5.86516e−26`、`0`、`4.40081e−16`；对应较松 Lipschitz/评估误差上界为 `3.10906e−15`、`1.06581e−14`、`2.13163e−14`、`3.10906e−15`。分母跨零时批次弃权，12/12 ratio boxes abstain，`epsilon_num=null`。诊断调用分母 planned/valid/failed/abstained=`5/4/0/1`；非弃权 q operand boxes=`48/48/0/0`；bounded score cells planned/scored/failure-overrides/abstained=`12/12/1/0`；失败 override 是已评分 outcome，单列计数而不从 denominator 删除。源 hash **6/6**、artifact hash **10/10**；定向测试 **5 passed**、D06/IUT/evidence-adapter 集合 **40 passed**，全 PR #6 CPU suite **805 passed in 171.07 s**，图已目视检查。

**它关闭了什么：**在前提成立时，从已审核的 `C/A/f0` 外向 operand boxes 到 bounded block-score 绝对数值误差上限的数学/代码映射，不再必须任意填入 `epsilon_num`。**它没有关闭什么：**合成 box 不证明包含生产 evaluator 实际使用的 `C/A/f0`；本轮也未从不可变配置级 raw bytes 构造并独立审阅这些 boxes。生产 receipt 仍须绑定原始 `C/A/f0`、reference `f0` 版本、配置/时间/三臂与 macroblock IDs、失败/恢复完整分母、q-map/score/IUT 源和运行 dtype，并由独立 reviewer 认可 enclosure-generation。IUT 后续 contrast/reduction 的 float64 margin 仍单独处理；数值误差界不提供统计 coverage。若任何 `A` 或 `f0` 的外向下界非正，必须 fail-closed，不得输出 epsilon。Optimize D06/D04/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**后续工作：**先由独立审阅者用公开、可重新计算的 operand byte fixtures 检查生成 boxes 的 completeness 和关联性；再为真实 `C/A/f0` 生产 reader 形成 source-bound outward interval receipt，并用现有 evidence adapter 验证 IUT 只接受绑定同一 score matrix/map/IDs 的 reviewed receipt。任何合成测试通过不能升级为生产资格；没有不可变来源与 review receipt 时必须保留弃权。

### 2026-12-01 D11 Clenshaw recurrence 的 exact-dyadic local-error bound

对上一节仍缺的 Clenshaw CPU 算术边界新增 [`d11_clenshaw_rounding_bound.py`](d11_clenshaw_rounding_bound.py) 与[诊断报告](d11_clenshaw_rounding_20261201_v1/README.md)。helper 对三个确定性、小型、稠密、实对称 synthetic `X` 逐项运行现有 degree-4 NumPy Clenshaw 运算，把存储的 binary64 `X`、`psi`、controls 和系数解释成精确 dyadic 输入；每步以 `Fraction` 重放同一存储操作数上的精确更新，记录实际浮点更新的局部 residual `e_k`。再精确核验

```text
computed_output − Σ_k a_k T_k(X) psi
  = Σ_k T_k(X)e_k + Σ_k (a_k,float − a_k,exact)T_k(X)psi
```

对完全对称的存储 `X`，用最大绝对行和给 `||X||₂≤s`；`s=max(1,row_sum_bound)` 时 `||T_k(X)||₂≤T_k(s)`。逐残差范数与 control-transform rounding contribution 均向外包络，并再次检查输出误差的 exact-rational norm 被总界覆盖。合约收缩矩阵、`||X||` 略大于 1 的矩阵、含 `−1/+1` 端点的对角矩阵三个 case 均通过恒等式与包含检查。实际误差上界约为 `6.24e−17, 9.99e−17, 6.34e−18`；对应总界分别为 `1.39e−16, 2.83e−16, 1.28e−16`。图左并列 exact-dyadic 误差与传播总界，图右按 Clenshaw recurrence residual 和 Bernstein→Chebyshev 系数舍入拆分；完整有理数、分步 residual、source snapshot 与 SHA-256 在报告包中。

定向测试 **8 passed**；PR #6 全仓 CPU suite **818 passed in 161.90 s**。报告 source snapshot 和 artifact hash 在构建测试中逐项复核，拒绝非对称/非有限/复数/形状不符输入，且输出目录拒绝覆盖；图已目视检查。此证据只涵盖当前 NumPy 更新顺序作用于这些 stored 小型 dense 数组。它没有认证 production sparse/matrix-free `H` application、真实 links 与 reader 字节/顺序完整性、GPU/MPI/backend reduction、`G` sandwich 运算误差，也不提供物理风险分数或 SLSQP/Chebyshev/trainable-W 同预算优劣结论。D11 与整个 Optimize 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一步必须接真实执行链而非继续加 toy 矩阵：**在不打开未授权 sealed data 的前提下，先为 RunSpec 定义一个 source-bound operator-application receipt：绑定 canonical dtype/shape、site/direction/link 顺序、完整覆盖计数及 snapshot hash；把真实 `H` 的 application residual/rounding enclosure 与本节 Clenshaw identity 合成 end-to-end filter bound，并补 `G²P₄G²` 的应用误差项。之后将同一 source snapshot 和 RunSpec 下的 degree-4 Chebyshev、SLSQP 与 trainable-W 配对，记录 setup/solve/total cost、失败臂和 bounded block-risk receipt。真实 source 或有界误差输入缺席时按弃权记录，不能由本报告推定生产误差小于 `1e−16`。

### 2026-12-01 D11 periodic matrix-free complex stencil 的 exact-dyadic roundoff

继续把上一节从 dense-real 矩阵推进到当前 `apply_hopping_filter_cpu` 的实际 CPU matrix-free 路径，新增 [`d11_matrix_free_clenshaw_rounding.py`](d11_matrix_free_clenshaw_rounding.py) 与[图文报告](d11_matrix_free_clenshaw_20261201_v1/README.md)。在 `2×2×2` periodic lattice、`(z,y,x,color,nrhs)` 布局与单 RHS 下，helper 将存储的 complex128 link/field 的实部和虚部均视为精确 dyadic 数；按代码中的轴顺序显式构造 exact `X=S/6=I+H/6`，其中 `S` 是 forward `U_d(x)` 与 backward `U_d(x−d)†` stencil。先核验 exact Hermiticity，再以 exact-complex 模长的向外上界求最大 row-sum，作为 `||X||₂` 上界。递推阶段逐次测出 `apply_kernel` complex NumPy 路径相对 exact Fraction 更新的局部 residual，并精确验证误差经 `T_k(X)` 传播的恒等式与系数转换舍入项；instrumented output 同时与 `_clenshaw_apply` 和公开 `apply_hopping_filter_cpu` 逐位相等。

三组 links 为 identity、`diag(i^k,i^-k,1)` root-of-unity、以及其乘 determinant-one 三循环，都是由简单根单位元精确构造的 SU(3) synthetic links。三者的 exact operator dimension 均为 24，`||X||₂` outward upper 均为 1。实际输出误差上界分别为 `4.67e−16`、`3.77e−16`、`3.07e−16`；总传播界分别为 `9.22e−16`、`8.46e−16`、`7.41e−16`。图左比较逐案 exact-dyadic error 与 total bound，图右拆开 stencil/recurrence residual 和 control-transform rounding；完整 links、field、step residual、有理数、源快照与哈希均随报告保存。

定向 `tests/test_optimize_d11_matrix_free_clenshaw_rounding.py` **6 passed**；PR #6 全仓 CPU suite **824 passed in 172.22 s**。报告中的 source snapshots 和 artifact hashes 由构建测试逐一核对，非法非幺正输入拒绝、图已目视检查。**边界：**这条路证明的是 2³ synthetic periodic CPU stencil，对 complex 算子比上一节 dense-real screen 更贴近代码；它不认证 production reader 的 source bytes/全链接顺序、真实 gauge 的 SU(3) provenance、GPU/MPI backend rounding，也没有包括外侧 `G²` 应用误差或物理 optimizer comparison。Optimize D11 与其余 Optimize gates 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**后续执行**不应继续变换 synthetic link pattern，而应把同一 exact residual/replay 接到获准 snapshot reader 的真实 canonical link bytes，并为 production dtype、site/direction 覆盖计数和 source hash 生成 receipt；然后单独包住外侧 `G²` 的两次 matrix-free application，形成 end-to-end filter enclosure。只有同一 RunSpec 和 source IDs 下的 degree-4 Chebyshev、SLSQP、trainable-W 三臂 score 与全成本 receipt 齐备，才能回答 learned smear 是否优于基线。GPU/生产输入缺席时继续 abstain，不把小格 CPU 数值外推成物理误差预算。

### 2026-12-01 D11 完整 matrix-free `G²P₄(H)G²` CPU 算术误差分解

接续上节的明确缺口，新增 [`d11_gaussian_sandwich_rounding.py`](d11_gaussian_sandwich_rounding.py)、诊断脚本 [`d11_gaussian_sandwich_diagnostic.py`](d11_gaussian_sandwich_diagnostic.py) 和[三情景图文报告](d11_gaussian_sandwich_20261201_v1/README.md)。对 identity、diagonal-root、phased-cyclic 三组 `2×2×2` complex128 合成 SU(3) links 与固定 seed field，沿真实 CPU `apply_gaussian_sandwich_cpu` 路径逐项比较精确 dyadic target `G²P₄(X)G²ψ`；`X=S/6=I+H/6` 由原有周期 matrix-free stencil exact reconstruction 得到。每个 link 均通过精确有理数 `U†U=I`，fixture 另外构造并验证 determinant 为 1；因此 `||X||₂≤1`，由 Bernstein controls 得 `||P₄||₂≤1`，而 `||G||₂≤1+6|α|`。

误差拆成 pre-`G²` local residual、在实际 prefiltered vector 上测得的 `P₄` application residual、post-`G²` 每步 residual。报告以 complex `Fraction` 精确核验

```text
z_computed − G²P₄(X)G²ψ = G²P₄(X)d_pre + G²d_filter + d_post
```

再按各 stage 的 `||G||₂` 传播系数给总上界。instrumented stage 输出与公开 CPU sandwich helper 位级相同。三个 case 的 exact output-error norm upper 分别为 `4.1887e−15`、`3.3400e−15`、`1.6071e−15`；stage-propagated 总界分别为 `1.2346e−14`、`9.7876e−15`、`7.2554e−15`。图左对照实际 exact-dyadic error 与传播总界，图右分出 pre-filter、filter 和 post-filter 误差贡献。

定向 `tests/test_optimize_d11_gaussian_sandwich_rounding.py` **6 passed**；测试重建报告并核验 source snapshots、artifact hashes、no-clobber 和 error containment；`py_compile` 通过。PR #6 全仓 CPU suite **830 passed in 153.22 s**，`git diff --check` 通过。**证据边界：**只覆盖 24 维、synthetic periodic CPU complex128 路径；不能认证 production reader bytes/全链接覆盖、真实 SU(3) provenance、GPU/MPI 舍入、D11 物理 risk，也没有比较同一 RunSpec 的 degree-4 Chebyshev、SLSQP 与 trainable-W。D11/Optimize 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。图和文本不构成真实数据测量或物理通过结论。

**接下来执行：**停止扩增 synthetic pattern；在授权边界内把 exact residual replay 绑定到真实 canonical source snapshot、dtype、shape、site/direction 顺序及完整覆盖计数，并单独审阅 reader 所消费的 bytes。取得真实 receipt 后，再在同一 RunSpec / source IDs / macroblocks 下同时跑 degree-4 Chebyshev、SLSQP、trainable-W，保存 setup/solve/total cost、失败臂、bounded block-risk 输入和逐臂误差图。任一源身份、统计 receipt 或 GPU/MPI 运行证据缺失时，记录 abstain 并保留当前状态。


### 2026-12-01 理论约束复核：D04/D06/D11 可冻结输入与证据门

本节由理论复核补充可直接执行的推断边界，不更改已有研究合同、r_star、两个 D06 comparison 或 D11 degree-4 算符，也不声称生产证据已经齐备。

**D04 reference / GOF。** 候选臂仍共用独立、candidate-blind E-chain reference。只有在 reference rows 确实服从事前固定的 Gaussian 模型、协方差/配置轴相关结构已独立给定、支持秩固定且未由同面板选秩或 shrinkage 时，才可用 exact chi-square 路径：`Q_min <= Q(theta_true) ~ chi2(rank)`。理论上的保守拒绝规则是精确全局 `Q_min > q_(1-alpha)`，其中 `Q_min <= Q(theta_true) ~ chi2(rank)`；数值实现只有在取得全局最小值的可认证下界、且该下界仍越过完整 support-rank 临界值时才能拒绝。局部优化输出只是全局 `Q_min` 的上界，不能据此拒绝；拟合器的 `gof_p_approx` 也不能替代校准。若 row-covariance `R` 从同一面板估计、协方差被 shrink、存在重尾或 rank/data-dependent，需独立 nested calibration；unknown/estimated `R` 不可套用 known-`R` Hotelling-F 结果。诊断图/文本需并列：完整 support rank、理论阈值、`Q_min` 与候选真值 `Q(theta)` 的方向、边界/失败 refit 分母。

**D06 estimand / 联合决策。** `r_star=10/9` 等价于严格要求 `R_W/R_c < 0.90`，两个 comparator 分别是 same-budget SLSQP 与固定 degree-4 Chebyshev。raw-risk ratio 与 bounded block-risk 是不同 estimand；如两者都可触发同一确认性主张，必须事前规定 gatekeeping 或共享总 alpha，不得看到结果后择一。bounded route 中，有明确 RunSpec 证据的 solver failure 对该臂记 loss `1` 并留在 planned denominator；缺文件、坏数据或来源错绑是 `ABSTAIN`，不能伪装成 solver failure，也不能 drop block。decision-only IUT 的数值误差若由独立 receipt 给出，contrast LCB 至少扣 `(1+r_star)*epsilon_num`；该 IUT 联合放行/弃权，不产生风险 ratio 的置信区间。文字流：`同 macroblock IDs / 三臂同预算 -> planned outcomes -> 算法失败记 1；数据缺失弃权 -> 两个固定 contrast 各自过 LCB -> gatekeeping / TV / 数值误差同时满足才联合放行`。

**D11 算符 / 生产误差。** 保持已冻结 `H=sum_i(T_i+T_i†-2I)`、`y=I+H/12`、`G=1.6I+0.1H` 与 `G²P₄(H)G²`；SLSQP 和 trainable-W 都须在相同 source、RunSpec、calls 与总成本口径下比较。此前 exact-dyadic CPU sandwich 只覆盖 synthetic operator；现已补充 pinned public Q0 单个完整 `16³` spatial slice 的 exact-dyadic `G²P₄G²` CPU replay。它仍是 topology-selected gauge-only arithmetic fixture，不能替代 production receipt。正式 receipt 还需绑定获准 RunSpec source 的 canonical dtype/shape、site/direction/link 顺序、完整覆盖和 snapshot hash，独立验证 SU(3) determinant 与 worst-link Gram residual，并提供 production operator/Clenshaw/outer-G² 的误差项。若使用近酉扩谱 guard，epsilon 必须来自同一 captured links 的可审上界；不得以普通 binary64 Gram probe 充当该上界。诊断顺序：`captured links -> exact source/order receipt -> SU(3)/residual enclosure -> pre/filter/post error budget -> 同 RunSpec 三臂 paired score/cost -> 独立 review`。

图文诊断的判读统一使用 planned/valid/failed/abstained 分母；所有公式路线若因假设缺证而启用，只能标 conditional/synthetic。D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed，直到相应 reference、coverage、生产来源、全成本和审阅收据齐备。

### 2026-12-01 D11 接入公开真实链接的 CPU reader/slice smoke

为结束“没有任何真实 link bytes 可用于 reader-path 开发”的局部边界，本轮复用 Wilson 节的 pinned LATTICE2025 Q0 文件：作者 commit `032520642d25c3570300168ee6312823b8934550`，bytes SHA-256=`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`、Git blob SHA-1=`dc5778fa09672311ec52d11af0b6e66b3b36c29f`。tensor 轴为 `(mu,x,y,z,t,color,color)`；脚本 [`d11_public_config_smoke.py`](d11_public_config_smoke.py) 明确转换到现有 helper 的 `(direction,z,y,x,color,color)`，并在全部 32 个时间片扫描三条空间方向的 link Gram 残差。

跨 32 个 t 的最大 spatial-link `||U†U-I||F` 为 `3.113436e-8`。在 `t=0`、固定 seed `20261201` 的 complex field 上，现有 CPU `apply_gaussian_sandwich_cpu` 接受了 caller cap `epsilon=1e-7`，使用 `b=[.2,.4,.6,.8,1]`, `alpha=.1`, `steps=2` 完成一次 `G²P₄(H)G²`；`||ψ||₂=111.142684`、`||output||₂=165.233476`。完整[报告和图](d11_public_config_smoke_20261201_v1/README.md)显示所有 32 个 slice 残差相对该 cap 的位置及 smoke 输入/输出范数。

该 cap 只是约为最大观察 Frobenius residual 3.21 倍的 binary64 调用参数，不是 exact-dyadic/outward certificate。Q0 是 topology-selected 单配置，随机场和控制点也不是任务 risk objective 或训练产物；因此本结果只关闭一个格式/layout/CPU helper 接通性缺口，不证明 SU(3) determinant provenance、GPU/MPI 舍入或物理性能。D04 candidate-blind reference、D06 bounded block-risk 的独立依赖/coverage calibration、planned macroblock 上 trainable-W 对同预算 SLSQP 与固定 degree-4 Chebyshev 的双比较和 setup/solve/recovery 全成本仍全未测。

**下一位执行者：**不再把随机 field norm 当成 smear 质量分数。D11 可继续对这份公开 tensor 的 stored link components 做 exact-dyadic worst-link residual/outward epsilon 和 full matrix-free stage error replay，明确标记为 parser/arithmetic development；若做到，必须保留整个输入 hash、完整 site/direction/time 覆盖及失败 denominator。要开始正式 Optimize 比较，先取得与目标 objective 相容、可审的非封存 input/RunSpec；同一 source/block IDs 和总预算同时跑 trainable-W、same-budget SLSQP、degree-4 Chebyshev，按 bounded block-risk 预注册规则将 solver failure 计入 planned 分母，分别留 setup/training/solve/I/O/recovery cost。Q0 单配置、别的 task 的校准输出或 synthetic NPZ 均不得替代 D04/D06 production receipt。状态继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 D11 三份公开 gauge 配置的 exact stored-link outward residual

在上一节 Q0 reader/slice smoke 后，新增 [`d11_public_link_exact_residual_diagnostic.py`](d11_public_link_exact_residual_diagnostic.py) 和[逐时间片图文报告](d11_public_link_exact_residual_20261201_v1/README.md)。脚本固定到 LATTICE2025 commit `032520642d25c3570300168ee6312823b8934550`，通过 allow-listed reader 读取 topology-selected Q0/Q2/Q8 三份 complex128 gauge-only tensor；每份逐点枚举全部 3 个空间方向和 32 个时间片，每份 `393,216`、合计 `1,179,648` 条 spatial link，planned/valid/failed/abstained=`1,179,648/1,179,648/0/0`。每个 binary64 实虚分量按精确 dyadic rational 处理，以精确 `U†U−I` 和向外平方根包络得到配置级 `epsilon`：Q0 `3.1134362602e-8`、Q2 `3.1133359835e-8`、Q8 `3.1132704815e-8`。图左逐时间片画出三方向最大值与旧 smoke caller cap `1e-7`；图右显示精确 outward epsilon 以及将其代入现有标量 D11 guard 后的 Bernstein floor。三个条件式 sandwich norm 上界约为 `6.5536003163`。

报告逐配置保留 worst-link 坐标、时间片 CSV、Fraction 上界、源/代码快照和 SHA-256 manifest；本轮 manifest **9/9** 匹配。它把此前的 synthetic/link-layout 边界推进到三份公开 stored link bytes 的全 spatial/time 覆盖，也表明旧 `1e-7` caller cap 对这三份数据是宽松 smoke cap；该 cap 本身仍不是 source-bound receipt。

**仍未关闭的门：**Q0/Q2/Q8 是拓扑挑选的 `Nt=32` quenched gauge-only development fixtures，不是独立 Markov blocks、Optimize RunSpec source 或 Pion valence source。此 exact residual 不证明 determinant-one SU(3)、生产 reader 消费相同不可变 bytes、遗漏链接为零之外的生产身份/授权，也不包含 stencil/operator、Clenshaw 或外侧 `G²` 浮点误差。它没有训练 W、比较同预算 SLSQP/degree-4 Chebyshev、D04 reference 或 D06 bounded-risk coverage；`physical_score=null`，D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`。

诊断流：`pinned Q0/Q2/Q8 bytes -> allow-listed tensor/layout reader -> 1,179,648 条 spatial link exact-dyadic residual -> outward epsilon -> conditional scalar Bernstein guard -> 停在 operator/source/RunSpec gate`。下一步优先在获准 source snapshot 上绑定 canonical dtype/shape、ordered link IDs 和生产 reader bytes，再合并 operator application、Clenshaw 与 outer `G²` 误差预算；随后才能在同一 RunSpec/blocks 下比较 trainable-W、same-budget SLSQP 与固定 degree-4 Chebyshev的 bounded block-risk 和全成本。缺少真实 source/RunSpec 时继续记录 abstain，不把 topology-selected public report 当 Optimize production receipt。

### 2026-12-01 public Q0 link 子格点上的 exact matrix-free Clenshaw 算术屏

为将 Clenshaw 核验从人工 SU(3) fixtures 再向真实 stored bytes 推进，新增 [`d11_public_subset_matrix_free_diagnostic.py`](d11_public_subset_matrix_free_diagnostic.py) 与[图文报告](d11_public_subset_matrix_free_20261201_v1/README.md)，并扩展 [`d11_matrix_free_clenshaw_rounding.py`](d11_matrix_free_clenshaw_rounding.py)：调用者现在可把单独获得的 link residual cap 显式传递给 audit 和 CPU baseline consumer，默认路径保持原有行为。

输入是 LATTICE2025 pinned Q0/282 gauge tensor，在源坐标 `(x,y,z,t)=(2,13,11,10)` 取 2×2×2 空间 patch，共 24 条 spatial link。link bytes 经 allow-listed reader/hash 验证；exact-dyadic link helper 给出最大 `||U†U−I||₂` outward upper `3.1134362602e-8`，所以 audit 显式使用原有 `1e-7` CPU consumer cap。以 seed `20261202` 的 complex128 RHS 和 controls `[.2,.4,.6,.8,1]`，构造 24 维 exact Hermitian hopping operator；instrumented recurrence 与现有 CPU helper 输出逐位一致，exact Fraction error identity 通过，exact output difference norm upper 为 `4.53248e-16`，局部递推与系数舍入传播总界为 `1.67286e-15`（其中 local `5.23924e-16`、coefficient `1.14893e-15`）。图左比较实际差异与总界，右图逐阶展示传播残差贡献；link denominator `24/24/0/0`，source/artifact hash manifest `12/12`。

这补的是一个公开 bytes 上的局部 CPU arithmetic 屏，不是原始 `16³` operator 的限制：截出的 patch 在小格点上局部 periodic wrap，因此 patch 边界邻接不同于完整 source。也未覆盖其他 links、全格点 operator、outer `G²`、GPU/MPI、RunSpec source authorization、同预算三臂比较或风险统计。不得把 `~1e-15` 外推为生产误差预算；D11/D04/D06 与 Optimize 总状态仍 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed。

诊断流：`pinned Q0 bytes/hash -> 选取含最坏 link 邻域的 24-link patch -> exact residual cap -> matrix-free CPU Clenshaw -> exact Fraction identity 和 propagation bound -> 标记局部周期边界并停止`。下一步只有在获准的完整 production snapshot 与真实边界/ordered-link contract 到手后，才做全 source 的 operator 与 Clenshaw outward replay，并把 pre/post `G²` 误差加入预算；再以同一 RunSpec、source IDs 与 macroblocks 比较 trainable-W、same-budget SLSQP 和固定 degree-4 Chebyshev。缺少该 snapshot 时不以扩大 synthetic patch 数替代生产证据。

### 2026-12-01 D11 pinned public Q0 full-slice exact `G²P₄G²` CPU replay

为避免继续增加 synthetic link pattern，新增 [`d11_public_fullslice_matrix_free_diagnostic.py`](d11_public_fullslice_matrix_free_diagnostic.py) 与[完整空间切片 Clenshaw 图文包](d11_public_fullslice_matrix_free_20261201_v1/README.md)，再新增 [`d11_public_fullslice_sandwich_diagnostic.py`](d11_public_fullslice_sandwich_diagnostic.py) 与[含外侧 `G²` 的 full-slice 图文包](d11_public_fullslice_sandwich_20261201_v1/README.md)。两者都由 allow-listed reader 读取 pinned LATTICE2025 Q0；archive SHA-256=`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`。取 `t=10` 的完整 `16³` slice，轴转换为当前 helper 的 `(direction,z,y,x,color,color)`；不是 patch，未改变 slice 内周期邻接。

exact-dyadic `U†U−I` receipt 覆盖 **12,288/12,288** spatial links，planned/valid/failed/abstained=`12,288/12,288/0/0`，epsilon outward upper=`3.113436260207099e−8`。稀疏 exact operator `X=Σ(T+T†)/6` 维数 `12,288`，`221,184` 个非零项与 `221,184` 个 Hermiticity 对照全部精确匹配，row-sum norm upper=`1.7118344423520104`。固定 RHS seed=`20261203`、controls=`[0.2,0.4,0.6,0.8,1.0]`、`alpha=0.1`、左右各两步；按现有 CPU helper，`G=I+alpha Σ(T+T†)=I+6 alpha X`，也与冻结 `1.6I+0.1H` 且 `H=Σ(T+T†−2I)` 一致。

**本次结果：** instrumented full-slice `G²P₄G²` 与 `apply_gaussian_sandwich_cpu` 字节一致；complex Fraction stage identity

```text
computed − G²P₄(X)G²ψ = G²P₄(X)d_pre + G²d_filter + d_post
```

精确成立。实际 exact-output error norm upper=`4.7205404392e−14`，总传播上界=`2.3673515755e−13`。分项图左并列实际误差与总界；图右显示 pre-G² 误差经 P₄ 与 post-G² 传播贡献 `1.5202307184e−13`、filter 误差经 post-G² 贡献 `5.3371166081e−14`、post-G² residual `3.1340919637e−14`。对应未传播的 pre/filter/post error norm upper 分别为 `2.8796899391e−14`、`1.2988412088e−14`、`3.1340919637e−14`。Clenshaw-only full-slice report 另显示 actual `9.3887541564e−15` 对总界 `6.4656263194e−14`。两个图已目视检查；sandwich package 的 source snapshots **10/10**、artifact manifest **16/16** 匹配。诊断脚本完整退出码为 0；按本轮工作规则未运行 pytest。

**它关闭的边界：**现在有公开 canonical bytes 上完整空间切片、真实链接 layout、exact stored-link residual、periodic sparse X、Clenshaw 及两侧 G² 的 CPU arithmetic 闭环；不再只依赖人工 link fixture 或局部周期 patch。**它没有关闭的边界：**Q0 仍是 topology-selected quenched gauge-only development fixture，不是授权 Optimize RunSpec、独立 Markov blocks 或物理 risk sample。stored-value Gram certificate 不证明 determinant-one SU(3)、生产 reader 部署/来源授权；只覆盖一个 t slice 和单 RHS；CPU Fraction replay 不覆盖 GPU/MPI 后端、D04 reference、D06 bounded block-risk calibration、训练 W、same-budget SLSQP/degree-4 Chebyshev paired scores 或全成本。图中的随机场与 controls 是算术探针，不是 smear-quality 分数。继续保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

下一步只走生产 evidence gap：拿到明确获准的 Optimize source/RunSpec 后，绑定 canonical bytes、dtype/axes/ordered IDs 和完整 planned denominator；独立审阅 SU(3) 与 runtime reader identity、确认 GPU/MPI 后端误差预算；同 source/macroblock/成本规则并行比较 trainable-W、same-budget SLSQP 与 degree-4 Chebyshev。没有该授权输入时，应继续记录 production gate 为 `ABSTAIN`；不再通过增加 Q0 时间片、配置或 synthetic pattern 来暗示生产结论。

### 2026-12-01 D11 Bernstein 控制点到 Chebyshev Clenshaw 的全切片精确交叉核对

为独立检查控制点基底变换，而不只复用 Clenshaw 系数路径，新增 [`d11_public_fullslice_bernstein_diagnostic.py`](d11_public_fullslice_bernstein_diagnostic.py) 和[全切片图文报告](d11_public_fullslice_bernstein_20261201_v2/README.md)。allow-listed reader 重新认证同一 pinned LATTICE2025 Q0/282 archive，SHA-256=`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`；取完整 `t=10, 16³` 空间片，links 按 `(direction,z,y,x,color,color)` 输入 exact sparse Hermitian `X=Σ(T+T†)/6`。固定 seed `20261203`、binary64 controls `[0.2,0.4,0.6,0.8,1.0]`、`alpha=.1`、左右各两次 `G`。

新的参考实现直接对 `Y=(I+X)/2` 作 exact-Fraction de Casteljau 递推 `p_i ← p_i+(I+X)(p_{i+1}−p_i)/2`，用 10 次 exact sparse vector update 计算 degree-4 Bernstein 多项式；它与精确有理 Bernstein→Chebyshev 转换再算出的 filter 向量逐分量相等，左右 `G²` 后也逐分量相等。新鲜运行的 binary64 `G²P₄G²` 输出与 exact Bernstein 目标之误差平方再次精确匹配前一报告，范数 outward upper=`4.7205404392e−14`，低于之前 stage-propagated bound=`2.3673515755e−13`。图中精确零只用 `1e−18` 绘图底线显示；数值表和 JSON 保存精确分数。`python -m tasks.optimize_gaussian.d11_public_fullslice_bernstein_diagnostic` 返回 0；`py_compile`、`git diff --check` 通过；source snapshots **10/10**、artifact hashes **16/16** 全匹配，CSV 为 LF，图已目视检查。本轮未运行 pytest。

文字流：`pinned Q0 bytes -> full-slice exact sparse X -> 直接 Bernstein de Casteljau -> 精确 Chebyshev 变换路径 -> filter 与 G² sandwich 均逐项相等 -> 新鲜 CPU 输出落在既有 outward bound 内`。这关闭的是同一公开 source/operator 下控制点多项式基底转换的独立算术交叉核对；不认证 SU(3) determinant、生产 reader/kernel、GPU/MPI、D04 E-reference、D06 bounded block-risk、trainable-W 对 same-budget SLSQP 或固定 degree-4 baseline 的风险优势与全成本。Optimize 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。下一步只有在获准 RunSpec 与独立 Markov blocks 到位后，按相同 source/macroblock/调用数与 walltime 对 trainable-W、SLSQP、Chebyshev 三臂配对比较；缺该输入时继续 `ABSTAIN`，不再扩充 Q0 单配置算术屏。

### 2026-12-01 D04 divided-difference 局部重参数化无全域收益，停止该分支

在 Taylor/Wedin continuous B&B 的 v23 未决叶盒上，做了一个仅用于区间条件数的可逆换基屏查：每个 PP channel 将 `(f(m0), f(m1))` 换成 `(f(m0), [f(m1)-f(m0)]/(m1-m0))`；A4P 第一列用 `f(m0)/m0` 及 `m0=0` 的解析导数极限。正质量间隔上是等列空间换基；`m0=0` 时允许保守扩大 span，不能误作等号。完整逐叶结果见[图文报告和 CSV](d04_divided_difference_unresolved_20261201_v1/README.md)：

![D04 divided-difference 换基在旧未决叶盒上的秩门与面积结果](d04_divided_difference_unresolved_20261201_v1/divided_difference_unresolved_screen.png)

诊断复核了原 56 个 feasible unresolved boxes：`rank_certified=1`、`rank_abstained=55`、错误 `0`；新界严格强于旧界的盒数为 `0/56`，新增排除面积为 `0`（全域 `0.000000%`），仍未决面积 `0.612703125`。预先设定只有新排除面积达到全域 `1%` 才值得全域重跑，因此结论为 `NO_GO_FOR_GLOBAL_BNB`。文字流：`v23 unresolved leaves -> divided-difference basis + analytic A4P limit -> interval rank gate -> 1/56 rank-certified, no stronger Q bound -> 0 newly excluded area -> stop this basis route`。

这关闭的是“先用该换基重跑全域 B&B 是否可能达到预定收益门槛”的方法筛查；它没有缩小 D04 的物理 identified set，也没有验证 known-`R`/matrix-normal 假设、独立 E-chain、reference coverage 或任何 production source。该负结果是合成算术诊断，不改 D04/D06/D11 的 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。后续不要重复此换基或把 1 个秩通过盒解释成 coverage；真正可继续的是取得 candidate-blind E-reference bytes/IDs 与独立 covariance/coverage 依据，再按已冻结 reference 规则做三臂共同核验。若该 source 仍无效，保持 D04 abstain。

### 2026-12-01 exact-geometry gauge-only paper is not the D04 E-reference or D11 RunSpec source

交叉检查 de Forcrand–Pepe 的[原始论文](https://arxiv.org/abs/hep-lat/0008016)：作者报告 quenched SU(3)、`beta=6.0`、`16^4`、500 个配置，并给出 center-projected Creutz 结果。该论文页/本轮定向检索没有带出 per-configuration link bytes、ordered trajectory IDs、checksums 或本项目的 RunSpec；论文图不能提供 D11 的完整 link snapshot，也不能给出 D04 所需 `kappa=0.14` PP/A4P-even/odd E-chain reference。

另查 Parrinello et al. 的[原始论文](https://arxiv.org/abs/hep-lat/9605033)：它报告 `beta=6.0, 16^4` 的 150 个配置、1000 sweeps thermalization、每 150 sweeps 保存一次，并说明分析所需保存的是选定动量范围的 Fourier-space `A_mu(p)`。这是一条方法/ensemble 记录，不是可直接输入当前 reader 的 per-configuration link/correlator package。

文字数据流：`16^4,beta=6.0 paper metadata -> link/correlator bytes + ordered IDs/hash absent from inspected paper/repository results -> D04 candidate-blind E-reference=ABSTAIN; D11 source-bound link receipt=ABSTAIN -> no synthetic substitute`。metadata leads `2/2/0/0`，task-compatible raw-package intake `2/0/0/2`（planned/valid/failed/abstained）。发现的只是几何/采样元数据，不改变 D04、D06、D11 分母或状态，也不证明公开网页之外不存在 archive。不要继续把文献曲线或 selected-momentum `A_mu(p)` 当成原始 link bytes；下一步只在公开数据目录出现可核验 manifest 时，读取其许可与文件清单并验证目标 action/IDs，随后复用现有 source-bound reader。否则停止这条重复文献线，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 `16^4, beta=6.0` 高统计 Wilson gauge lead：D04/D11 可行但未有 bytes

Boucaud 等人的[原始论文](https://arxiv.org/abs/hep-lat/0506031)报告 quenched Wilson SU(3)、`16^4, beta=6.0`、1000 个配置；先丢弃 10,000 updates，随后在 16⁴ 上每 100 sweeps 分析一次，并做 Landau gauge fixing。这是目前搜索到的最接近目标几何/作用量的高统计公开 metadata。若找到完整 link files，它可能供 D11 source-bound operator replay；重新在同一 snapshot 上求 Wilson-valence `kappa=0.14` 的 PP/A4P 则可能形成 candidate-blind D04 参考的原始材料。

论文和本轮定向检索没有给出 per-configuration links、ordered update/config IDs、checksums 或 PP/A4P correlators；ghost-propagator 数值不能代替 D04 E-reference，也不能提供 D06 三臂 paired score。文字流：`1000-config exact-geometry metadata -> no raw link/correlator manifest located -> D04 E-reference=ABSTAIN; D11 source-bound receipt=ABSTAIN; D06 paired risk=NOT RUN`。本节 metadata lead `1/1/0/0`，合格 raw-package intake `1/0/0/1`（planned/valid/failed/abstained）。该 1000-config 文章可能与上一节或其他 Landau-gauge 文献共享配置来源；在找到 IDs/hash 前，不将不同论文的 counts 相加或假定它是独立 chain。

下一步只查可访问的 supplemental/repository manifest；若没有 raw bytes，就停止对该文献系列的重复搜索。若文件出现，先锁定其 source identity、gauge transform/link layout 与 ordered IDs，再形成 PP/A4P E-chain/reference receipt及 D11 outward operator receipt；GPU/MPI 三臂优化仍需同 RunSpec、macroblocks、同预算 SLSQP 与 degree-4 Chebyshev 对照及全成本。未完成前 D04/D06/D11 维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 1998/2005 exact-geometry gauge-paper counts are not independent D04/D11 inputs

补查到 Becirevic 等人的[1998 年纯规范格点论文](https://arxiv.org/abs/hep-ph/9810322)：它也报告 `beta=6.0, 16^4`、1000 configs（同时有 `24^4` 数据），并描述 Metropolis/overrelaxation 更新。与 2005 年 `hep-lat/0506031` 的 `16^4, beta=6.0`、1000-config 文献记录相比，参数和数量相同，但两个公开记录没有 ordered IDs、链间映射或 raw-byte checksums；一个写 Metropolis/overrelaxation、另一个写 heatbath/Creutz-overrelaxation，也不足以证明配置序列相同或独立。故不合并为 2000 configs、不将配置数量当成 D04 independent E-chain，也不把它们当作独立 D11 source runs。

文字流：`two exact-geometry papers -> IDs/hash absent -> lineage and independence unresolved -> no PP/A4P candidate-blind E-reference or canonical D11 link receipt -> D04/D11 intake abstains`。新增 metadata-lineage screen `1/1/0/0`，合格 task-source intake `1/0/0/1`（planned/valid/failed/abstained）。只有拿到公开、可校验的 archive manifest 才继续谱系比对；没有时停止这组重复文献搜索。D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 DESY 高统计 `beta=6.0,16^4` 纯规范数据线索：D11 候选，不是 D04/D06 输入

Nakamura–Schierholz 的[2021 原始论文](https://arxiv.org/abs/2106.11369)报告 Wilson plaquette 纯 Yang–Mills、`beta=6.0`、`16^4` 和 4,000 configs；同一作者 2025 年的[gradient-flow 文章](https://link.springer.com/article/10.1140/epjc/s10052-025-14743-4)称 `16^4/24^4/32^4` 每组 5,000 configs，却说明没有新数据。DESY PUBDB 可见记录只有论文 PDF，本轮未找到 raw links、ordered IDs、trajectory/sweep 间隔、hash 或许可 manifest。配置数变化可能反映后续数据更新，也可能是口径差异；在 source snapshot 到位前不能确定，也不与其他文献数目相加。

若原始 links 后续可取得，`16^4` Wilson gauge snapshot 仅可作为 D11 operator/source-replay 候选；仍须核实 canonical RunSpec、完整链接顺序/覆盖、SU(3) 与数值误差 receipt。同一数据没有 candidate-blind `kappa=.14` PP/A4P E-chain，因此不能成为 D04 reference；没有三臂共同 macroblock score，也不能进入 D06 bounded-risk/ratio comparison，更不能代替同预算 SLSQP 与 degree-4 Chebyshev 实测。文字流：`exact-action/geometry paper metadata -> 4000 vs 5000 unresolved; raw links/IDs absent -> D11 candidate only; D04/D06 intake abstains`。metadata discrepancy screen `1/1/0/0`，符合任务的 source package intake `1/0/0/1`。无可校验 manifest 时停止此文献线，D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-01 Ohata–Suganuma exact `S16T16` metadata is not an Optimize source package

补入一个精确几何/作用量候选：[Ohata–Suganuma, Phys. Rev. D 103, 054505 (2021)](https://doi.org/10.1103/PhysRevD.103.054505)。论文直接报告 quenched SU(3)、standard plaquette action、`16^3×16, beta=6.0`、periodic gauge-link BC；该 lattice 生成 300 configurations，5000 sweeps 热化后每 500 sweeps 保存。文章后续的 KS-fermion propagator/chiral-condensate 分析另报告 100 configurations，但没有给出该子集的 config IDs。故这些是两类论文级计数，不能视作本任务的 source-bound E-chain 或独立宏块数。

该元数据对 D04 的目标 geometry 有参考价值，但文章没有提供本合同要求的同 snapshot Wilson-valence `kappa=.14` PP-even/A4P-odd configuration-level reference arrays，也没有 candidate-blind E-chain、独立 Markov/coverage receipts。APS article 页面未见 per-configuration raw-link payload、manifest/checksums 或数据附件；这只描述本次检查的公开页面。若后续有 raw links，需按许可与 byte identity 审阅后才可重新生成 D04 correlators；原论文 KS 结果不能代替它们。该 source 也没有 D06 的 trainable-W/SLSQP/Chebyshev 同 source/macroblock 输出，D11 仍需要 canonical RunSpec 与实际 link receipt。

文字流：`S16T16 / beta6 / quenched plaquette metadata -> 300 generated / 100 analyzed, IDs unresolved -> no captured raw links or PP/A4P E-chain -> D04 intake 1/0/0/1; D06 paired risk 0/0/0/1; D11 RunSpec source 1/0/0/1 -> retain NOT_READY`。此 lead 的 metadata denominator=`1/1/0/0`，不增加任一物理 measurement denominator；Optimize 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 D06 reference f0 的统计不确定度与 epsilon_num 分账

现有 D06 数值诊断已把 epsilon_num 定义为从 C/A/f0 已覆盖 operand boxes 到同一个已声明 q/score estimator 的确定性算术误差；它不是 reference-fit 的统计误差。又因 q_theta(t)=C_theta(t)/(A_theta f0(t))，若 f0 来自有限独立 E-chain，plug-in 值本身是随机的。必须在 D06 claim 中选定以下 estimand 路径，禁止把两种不确定度混为一个 epsilon：

1. **条件 estimand（可复播、默认安全路径）：**把 candidate-blind 独立 E-chain、fit window/model、协方差与所得 f0_hat(t) 冻结为 D06 reference snapshot；D06 比较定义为“相对于此 snapshot 的三臂 bounded block-risk”，并明确不外推成对真基态 f0(t) 的总体风险结论。要求 snapshot/hash、拟合诊断、reference 与优化链身份独立、失败分母及 candidate-blind receipt。现有 score/Markov/IUT 和数值误差 contracts 只对这个 conditional target 作陈述；epsilon_num 仍只覆盖浮点/区间映射。
2. **总体基态 estimand（扩展合同）：**独立 E-chain 必须产生对整条 f0(t) 曲线联合覆盖的 outward confidence set F0（协方差/跨时相关和拟合选择均纳入），且每个目标时间点的 f0 下界严格为正；否则 ratio 无界并弃权。reference fit 的模型失配/截断偏差需另有审阅过的 envelope。对同一 F0 中的 reference，逐宏块重算/外包三臂 q 与 bounded scores，再对整个集合取最不利 D06 两个 contrast；只有对全部 f0∈F0 两个 IUT 下界均越过 r_star=10/9 才放行，否则 ABSTAIN。把 reference-set miss probability alpha_ref 纳入相应路线的整体错误预算。decision-only bounded IUT 必须版本化分配 alpha_ref + alpha_IUT + TV <= .05；两个固定分量各使用同一个 alpha_IUT，不作 IUT 内部 Bonferroni。bounded simultaneous route 则要求 alpha_ref + Σ_j alpha_j（以及该路线另计的 TV）<=.05，并重新核对其三事件分配。raw-risk ratio route 要求 alpha_ref + alpha_SLSQP + alpha_Cheb <=.05；只有 alpha_ref=0 时才沿用旧的每项 .025。任何路线都不能重复消费同一 alpha，也不能把 bounded IUT 逻辑移植到其他 estimator。
3. **数值误差另计：**在每个可接受 f0∈F0 上，由 outward operand arithmetic 算 epsilon_num，再将它按既有 IUT 公式扣除 (1+r_star)epsilon_num 及单独的 reduction margin。统计置信集合遗漏、拟合模型偏差、Markov/TV 与舍入误差是不同来源；不能用观察到的 bootstrap spread 当成 deterministic rounding cap，也不能用更大的 epsilon_num 伪造统计 coverage。

图/文字流程：

    独立 candidate-blind E-chain -> joint f0 fit/confidence set F0
      -> conditional snapshot target OR robustly sweep all f0 in F0
      -> per-arm q -> bounded block scores -> paired D06 contrasts
      -> statistical alpha_ref / Markov alpha / path-TV ledger
      -> separate outward epsilon_num and float64 reduction margin
      -> both fixed contrasts pass -> draft; otherwise ABSTAIN

当前合同的 r_star、same-budget SLSQP 与固定 degree-4 Chebyshev 两项 comparator、bounded block-risk estimand均不变；本节不调 alpha、不改代码、不生成新的 f0 或物理分数。它把 reference estimand 语义列为待独立 review 的设计选择：现有生产 receipt、真正适用的 reference CI、candidate-blind E-chain bytes 仍缺，故不能自行宣称总体基态结论。下一位执行者先审阅两条路径并在 immutable D06 contract 中明确选定；若选总体目标，再实现 F0 上的鲁棒 score/contrast enclosure 与 alpha ledger，并用文本图或二维 f0 扰动图展示哪一块导致 pass/abstain。若 reference 置信集合、source identity 或失配误差界不能闭合，保留条件 estimand 或 abstain，维持 NOT_READY/UNCERTIFIED、physical_score=null 和 sealed data closed。

### 2026-12-02 D06 shared f0 reference 的鲁棒 contrast 示意图

新增 [诊断脚本](d06_reference_f0_sensitivity.py)、[双面板图文报告](d06_reference_f0_sensitivity_20261202_v1/README.md) 与定向测试。诊断复用生产代码的 ell(q)=min((q−1)^2,1)、固定 t=(2,3,4,5)、三臂顺序与 r_star=10/9；把 true f0 写成 s*f0_hat，因此三个 arm 同步按 q/s 重算。这是只有三个 synthetic paired rows 的确定性 sensitivity screen，不是 source-bound confidence set。

图左展示 shared reference shift 如何同时改变三个平均 bounded risks；右图对每个半宽 δ，计算整个共同尺度区间 [1−δ,1+δ] 上两个固定对比 R_c−r_star*R_W 的最小值，并取两者中较小的 robust joint margin。point snapshot s=1 时 risks 为 W=.020842、SLSQP=.242133、Chebyshev=.170158；±25% synthetic envelope 的较小 contrast 下界仍为 +.005755，而 ±30% 时变成 −.011998，因此此构造下 nominal point pass 不足以推出 reference-robust pass，扩大 reference set 会触发 ABSTAIN。profile grid 1801/1801、10/10 envelope rows 有效；物理分母 0/0/0/1。

![D06 shared f0 sensitivity profile](d06_reference_f0_sensitivity_20261202_v1/d06_reference_f0_sensitivity.png)

这幅图只沿一个“所有时间点相同相对偏移”的方向切过 f0 函数空间；真实 joint confidence set 可有跨 t 的相关形状、形状变化和非对称 outward bounds，不能用这条共同 scale 代替。它也没有统计 alpha_ref、Markov/TV、模型失配、failed solver 或 epsilon_num。下一步应以 candidate-blind independent E-chain 产生整条正值 f0(t) 的 joint confidence set 与单独 model-discrepancy envelope；用 interval/global optimization 对该集合的每一个 admissible f0 外包三臂每块 bounded scores，再将最不利的两个 paired contrast 和 alpha_ref 一并放入已版本化 alpha ledger。定向测试 3 passed；py_compile 通过、manifest 列出的 4 项 artifact SHA-256 全匹配，git diff --check 通过。本图不更改当前 contract、alpha、reference 或 D06 三臂结论；Optimize 仍 NOT_READY/UNCERTIFIED、physical_score=null、sealed data closed。

### 2026-12-02 D06 正值 joint `f0(t)` 盒：精确 blockwise robust-IUT 原型

上一节的共同缩放 profile 是一维示意；本节新增 [`d06_reference_f0_robust.py`](d06_reference_f0_robust.py)、[`d06_reference_f0_robust_diagnostic.py`](d06_reference_f0_robust_diagnostic.py) 和 [四维参考盒图文报告](d06_reference_f0_robust_box_20261202_v1/README.md)。令 `s_t=f0_true(t)/f0_hat(t)>0`、`x_t=1/s_t`，则每点损失是 `ell(q x)=min((qx−1)^2,1)`。对存储的 binary64 q 与 outward scale bounds 转成精确 `Fraction`；按所有 `qx=2` clipping breakpoints 分段，每段分别检查端点和二次多项式驻点，故不是采样网格近似。

该 reducer 对每个时间点在两个比较臂与 Trainable-W 之间使用**同一个** `s_t`，保留配对 reference 共偏差；再为每个 block 独立取最不利 `f0` 向量，形成固定有界函数 `h_b=inf_{f0 in box} d_b(f0)`。逐点有 `h_b<=d_b(f0)`，因此 `E[h]` 的 Markov 下界是任意盒内共同 reference 下 `E[d(f0)]` 的保守下界。Trainable-W 分母同理用每块 `inf score_W`；只有某个块的该下包络仍大于 uniform `epsilon_num` 才作为正分母 witness。每块各自选最不利 reference 比实际所有宏块共享一个 E-chain reference 更保守，但可避免对连续 f0 逐点检验后漏掉函数族多重性。

推断账本采用本原型的**预先声明默认值** `alpha_reference=0.01`（总 `.05` 中的 20% 用于整条正值 f0 曲线的联合覆盖）；固定 decision-only IUT 使用 `alpha_markov=0.04−TV`，同一 IUT alpha 用于两个固定 comparator、不再除以 2，path-TV 只付一次。例如 `TV=.002` 时账本为 `.010 + .038 + .002 = .050`。这是为本扩展选定的工作默认值，不是从 Optimize 数据校准出的最优分配；真实 joint F0 miss bound、candidate-blind independence、Markov gap、TV 与**在整个 F0 上一致有效**的 `epsilon_num` 仍须真实 receipt。实现只校验 receipt hash 格式，绝不把存在 hash 当成内容审查或物理认证。

![time-dependent positive f0 box sensitivity](d06_reference_f0_robust_box_20261202_v1/d06_reference_f0_time_box.png)

图左，三个 synthetic paired rows 的两项 robust contrast 随四个 `f0(t)` 坐标区间各自扩张而下降；SLSQP/degree-4 Chebyshev joint 下界到 `δ=25%` 仍为 `+0.005755`，`δ=30%` 时由 Chebyshev 降至 `−0.011998`。图右将同一盒的 exact blockwise 下界与“所有时间点共用一个 scale”对角切片比较；在 `δ=40%`，四维盒下 joint margin 为 `−0.062326`，共同 scale 切片则约 `−0.041062`。这说明忽略时间相关形状与允许逐 block 最坏取值会更保守；数值仅是合成公式演示，不能作为数据上的覆盖率、风险结论或物理 score。profile denominator=`10/10/0/0`，physical evidence=`0/0/0/1`。

定向测试 `tests/test_optimize_d06_reference_f0_robust.py` 覆盖 piecewise rational extremum 与密网格核对、随机盒内共同 reference 的下界性质、跨时间 box hull 的保守性、同一时间点 comparator/Trainable-W 共用 reference、失败 arm 仍计最大损失、alpha_ref/TV/IUT 分账与缺失 receipt 弃权、正值 scale 要求；加上前一节 sensitivity tests 共 **11 passed**。两个脚本 `py_compile`、`git diff --check` 通过；图、CSV、README 的 manifest SHA-256 匹配。

真实 candidate-blind E-chain 仍未提供，因此不能生成真实 joint positive confidence set 或 model-discrepancy envelope。下一步先完成 source-reader 的契约接线；其 CPU 合成 reader 诊断见下节。真实 coverage、identity、gap、TV、uniform epsilon receipts 仍缺时，结果继续 `ABSTAIN`，D06/Optimize 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-02 D06 `f0_box_iut` immutable source-reader 接线

新增 [`source_reader.py`](source_reader.py) 与 [`evidence_adapter.py`](evidence_adapter.py) 的独立 `f0_box_iut` 模式，并保留既有 `simultaneous` 与 point-reference `iut` 合同。新模式以一个 immutable route transaction 绑定三臂 q matrix、score maps、原始 `f0_reference` bytes、joint statistical confidence-set receipt、独立的 deterministic model-discrepancy receipt、reference/score chain-independence review、Markov receipts，以及对**合并后整个 F0 盒**一致有效的 numerical-error receipt。三臂必须捕获完全相同的共享 reference bytes；置信集声明还须绑定当前 `RunState` 中已验证 D04 reference-stage hash，否则 reader abstain。

统计边界固定为：joint `f0(t)` 四时覆盖，`alpha_miss_upper_bound<=0.01` 且 candidate-blind；discrepancy 以正的逐时 multiplicative intervals 和 statistical bounds 相乘，再用 `nextafter` 向外扩一 ULP。reader 检查 reference 与 score chain ID 不同、零 configuration-overlap 声明和 independent-review 状态，但这些字段是审阅声明，byte/hash 检查不证明其科学真实性。`epsilon_num` 必须覆盖所有 arm/block score 在 combined box 上的误差，并绑定 score matrix、三张 map、F0/discrepancy/independence receipts、reader/reducer 源码和 reviewer receipt；仅在 `f0_hat` 点上有效的 receipt 会拒绝。

文字流程与字段说明见 [`d06_reference_f0_source_reader_20261202_v1/README.md`](d06_reference_f0_source_reader_20261202_v1/README.md)。核心顺序为：`validated D04 stage hash -> immutable reference + joint F0 set + deterministic discrepancy -> positive combined box -> paired q matrix -> per-block exact least-favourable envelopes -> uniform epsilon + Markov/TV + alpha_ref ledger -> two fixed IUT contrasts + denominator witness -> source-byte gate -> draft/abstain`。推断账本是 `.01 + (.04-TV) + TV = .05`；当 `TV>=.04` 时 stationary alpha 已耗尽，必须 abstain。合成 reader pass 最多到 `DRAFT_PENDING_TASK_VALIDATION`，永不将 `physical_score` 设为非空。

定向命令 `python -m pytest -q tests/test_optimize_evidence_adapter.py tests/test_optimize_d06_reference_f0_robust.py tests/test_optimize_d06_reference_f0_sensitivity.py tests/test_optimize_snapshot_reader.py` 结果 **47 passed in 6.07 s**；完整 Optimize 集 `python -m pytest -q tests/test_optimize*.py` **323 passed in 119.11 s**。覆盖 synthetic 完整绑定 pass、alpha/reference identity mismatch、坏链独立声明、point-only numeric bound、无效 effect、过大 uniform error、adapter 绕过拒绝，以及旧 point-IUT/simultaneous reader 回归。该数字是 CPU fixture/软件合同测试，不是覆盖率或生产数据测试。

**后续真实物理输入仍未闭合：**需要 source-authorized、candidate-blind 且与 score chain 独立的 E-chain reference bytes/IDs；真实同时覆盖四个 `t` 且包含跨时相关的正值 F0 confidence set；对模型偏差有独立支持的确定性 outward envelope；D04 stage hash 与 raw reference 之间的完整 provenance；针对真实生产 reader 的两链独立性审阅；真实 macroblock `gamma_ps`、burn-in、path-TV receipts；覆盖整个 combined F0 box 的 q/score outward error proof；以及三臂同配置配对生产 scores。现有 integration 只检查 receipt 结构和 binding，不会拟合/校准该置信集合、不验证 chain independence，也不启动 GPU。不得以 synthetic success 关闭任何这些边界；Optimize 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 D06 shared-reference aggregate envelope IUT 收紧

按前节 reader 接线后的待办，新增 `reference_box_shared_mean_envelopes`：旧 reducer 允许每个 block 独立选择最不利 `f0`，而真实 E-chain 的 `f0(t)` 是所有 scored macroblock 共用的一条 reference。对固定 null comparator `j`，当前 q-only frozen-map estimand 的下界改为

```text
L_j(F0) = (1 / (4N)) * sum_{t=2..5} inf_{x_t in [1/u_t, 1/l_t]}
                   sum_{b=1..N} [ell(q_bjt*x_t) - (10/9)*ell(q_bWt*x_t)]
ell(z)=min((z-1)^2, 1),  x_t=f0_hat(t)/f0_true(t),  F0_t=[l_t,u_t].
```

由于 `F0` 是四时 product box，四个坐标可以分别求 `N` 个 paired block 累加后的分段二次全局最小值；按全部 `2/q` clipping breakpoints 排序并扫过各段，端点与区间内驻点用 `Fraction` 对存储 binary64 精确求值，复杂度每个时间坐标 `O(N log N)`。失败 arm 仍按 bounded loss `1` 进入 planned denominator。旧逐 block 最坏 envelope、正分母 block witness 和 `10/9` 两个比较臂均保留；共享 reference 下界另列并实际用于固定-null IUT。

**推断理由与限制：**在 E-chain 独立、预先冻结 score map 且真实固定 `f0*` 落入 joint `F0` 的事件上，`L_j(F0) <= mean_b d_bj(f0*)`。因此要求 `L_j(F0) - MarkovRadius - (1+10/9)*epsilon_num - reduction_margin > 0` 会蕴含固定真实 `f0*` 分量的误拒事件；IUT 仍对两个 comparator 各自使用同一个固定-null alpha，不需对连续 `f0` 或两个 IUT 分量另作 Bonferroni。这个论证不产生 F0 覆盖、模型偏差或 E/score 链独立性的证据。q-only 扰动合同还限定分子 `C` 与每臂 training-frozen amplitude `A_theta` 不随 `f0` 重拟；若生产端对每个 `f0` 重做振幅/协方差拟合，必须捕获拟合窗口、covariance、原始 operands 并联合优化 `A_theta(f0) f0(t)`，当前 reader 要弃权。

合成冲突 fixture 的流程和结果：

```text
seed=313 的 6 个 paired blocks, q~Uniform[0.65,1.9], F0_t=[0.72,1.28]
  -> blockwise F0: SLSQP=-0.423963, Chebyshev=-0.346066
  -> 一个跨全部 blocks 共用的 F0 向量: SLSQP=-0.195672, Chebyshev=-0.234644
  -> 下界分别收紧 0.228291 / 0.111423，但仍未越过 0
  -> synthetic reader 可以诊断更少的保守性，不能宣告 joint pass 或物理优势
```

这是针对旧 reducer 过度保守的 CPU 方法改进，不改变 D06 的 bounded block-risk estimand、alpha ledger、same-budget SLSQP 与 degree-4 Chebyshev 两个 comparator，也没有把失败格点改成成功。定向 `tests/test_optimize_d06_reference_f0_robust.py tests/test_optimize_evidence_adapter.py tests/test_optimize_snapshot_reader.py` **47 passed**。后续应跑全仓 CPU 回归并在新 reducer 源 hash 下重建/复审数值误差 receipt；旧 receipt 绑定旧 robust-reducer hash 时必须弃权。生产门仍需真实 source-authorized E-chain、joint F0 coverage/model envelope、独立性、Markov/TV 与 whole-box `epsilon_num`，不可把此 synthetic 屏当校准证据。

本节后续回归更新：增加交叉 block reference 冲突负控与 O(N log N) breakpoint sweep 精确交叉测试；定向组三文件为 **47 passed**，本工作树完整 `python -m pytest -q tests` 为 **873 passed in 174.66 s**。第一次全套曾因新增测试漏导入 `TIMES` 得 872/1；导入修正后复跑全套通过。D06 新代码提交 `c2f2cd9` 并已推送 PR #6。该全套数字验证代码接口/CPU 回归，不验证 F0 coverage 或物理输入。

### 2026-12-02 D04 budget-terminated outer projection 与 GOF compatibility gate

D04 的 `p>=0.01` 仅是合同中的模型/窗口兼容性筛选门；它不界定谱截断偏差、candidate/reference 选择偏差或 E-chain 失配。上一节已指出 exact known-`Sigma` 条件与 unknown/shrinkage `R` 的区别。若 interval branch-and-bound 触及预算上限，可保持保守 coverage 的算法合同是：仅当某盒有向外认证的 `Q_lower > q_(1-alpha)` 时才剪除；任何局部 feasible point 只能证明该点属于候选集合，不能排除其它质量；未排除或数值秩无法证实的盒在停止时全部并入质量外投影。结果可能很宽、无有限正下界或达不到 5% precision，但不能因此删去未决区域或把局部最优点称为 exact profile endpoint。

文字诊断：

```text
固定 E-reference 模型 / Sigma / rank / alpha -> 质量域初始盒
  -> certified Q_lower > chi-square cutoff: prune
  -> otherwise subdivide while budget remains
  -> budget stop: feasible witness 保留；所有未排除/秩退化盒并入 outer mass projection
  -> 报告 excluded / retained / unresolved boxes、projection width 与失败分母
```

只有 source-defined fixed model、已知 covariance/支持 rank，或独立 nested calibration 能支撑目标覆盖。现在已有的 D04 negative screens 不值得在同一 toy generator 上再细分；若以后新增 source/model，则用上面规则重建并明确 `p>=.01` 只是 compatibility gate。真实 D04 E-reference、model discrepancy 与独立 coverage 仍缺，维持 `NOT_READY/UNCERTIFIED`。

### 2026-12-02 D11 canonical-to-stored-to-computed 两段算符误差合同

D11 已证明 pinned Q0 stored links 上的部分 exact-dyadic CPU 算术，不等于 canonical source/kernel 到 stored links 的误差。后续若构造逐方向、对所有 site/configuration 同时成立的 link operator-norm boxes `delta_mu`，对当前 `H=sum_mu(T_mu+T_mu†-2I)` 的粗上界为

```text
||H_canonical - H_stored||_2 <= 2 * sum_mu delta_mu
Y = I + H/12,  ||Y||,||Y_tilde|| <= M
||P4(Y)-P4(Y_tilde)|| <= [sum_{k=1}^4 k |a_k| M^(k-1)] * ||Delta H||/12
```

最后一行用非对易矩阵恒等式 `A^k-B^k=Σ_j A^j(A-B)B^(k-1-j)`，因此不要求 `Y` 与 `Y_tilde` 可交换。若 `G=1.6I+0.1H` 且两个实例满足 `||G||<=M_G`、`||P4||<=M_P`，则

```text
||G²P4(Y)G² - G_tilde²P4(Y_tilde)G_tilde²||
  <= M_G^4 ||Delta P4|| + 0.4 M_G^3 M_P ||Delta H||.
```

这只是 canonical→stored / stored→computed transfer 的确定性项；同一 captured RunSpec 上的 Clenshaw、`G` 应用和 backend rounding 仍须另给同时向外的 arithmetic receipt，不能由 `||U†U-I||` 推出 kernel canonicality。逐文件 source/map/kernel identity、完整 link coverage、两方向误差 receipts、现有 160-call 限额及 setup/solve/total cost 需要分开绑定。文字流：`canonical source -> reviewed kernel -> stored links -> H/Y/P4/G application -> final outward operator budget -> same-source 3-arm paired cost/risk`。没有 source-bound 的 `delta_mu` 时，继续使用已有 exact replay 作 stored-input arithmetic screen，不再扩 Q0 时间片或 rhs synthetic patterns。


### 2026-12-02 三任务 CPU 续做后的 Optimize 外部输入边界

本工作树更新 Wilson F-lane interval outer helper 后，全仓 `python -m pytest -q tests` **881 passed in 177.46 s**；这是共同代码库的软件回归，不表示 Optimize 数据或 GPU 结果通过。Optimize 对比合同继续为 Trainable-W vs same-budget SLSQP 和 Trainable-W vs fixed degree-4 Chebyshev；bounded block-risk estimand 与已冻结 alpha / `r_star=10/9` 不变。

可继续的本地合成分支已有停止/范围判断：D04 Taylor B&B 已连续两档触发低收益停止，其他独立界在 56 个 unresolved boxes 上未超过 1% 全域 replay 门槛；不再重放同 generator 或加 node budget。D06 shared-reference 与 `f0_box_iut` 的 source-reader、精确 reference-box reducers 已接线；真实 F0 joint coverage、discrepancy 与 candidate-blind E-chain 不能由更多 synthetic boxes 替代。D11 exact stored-input CPU/公开-byte screen已有，不能把输入 residual cap 升格为 canonical kernel uniform bound，也不能从 CPU 结果外推 GPU rounding。

下一位执行者仅在获准且可校验的生产包到位后继续：

```text
D04: candidate-blind E-chain bytes + ordered IDs -> 同合同 reference fit/window/covariance -> failed denominator + independent coverage/review
D06: 三臂同配置 paired scores + independent joint positive F0 set/model envelope -> shared-reference robust IUT -> gap/TV + whole-box epsilon_num + cost ledger
D11: immutable production links + reviewed canonical kernel + all-link SU(3)/operator receipt -> canonical-to-stored-to-computed outward error -> same-RunSpec SLSQP/Chebyshev/W cost comparison
```

每条路线都要保留 raw bytes、ordered configuration/macroblock/link IDs、exact `RunSpec`/source hashes、failed/abstained denominator 与独立 review。若输入不完整就记录具体缺字段并 abstain；不得用已有 public Q0、summary 或 synthetic diagnostic 补成 Optimize 的生产 denominator。当前三项仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-02 D04 bootstrap p 值完成区间与 D11 Chebyshev 算符扰动界

**D04 GOF completion bracket。**原 bootstrap 规则把失败 refit 全计为超越，得到 `p_U=(1+e+f)/(B+1)`。这确实是任意补全失败统计量后的保守上端，可用于“所有补全都拒绝”的充分条件；但不能用它证明 `p>=.01` 的兼容门，因为较高上端会偏向放行。现两个 CPU diagnostic reducer 都同时保留

```text
p_L = (1+e)/(B+1)
p_U = (1+e+f)/(B+1)
e = 已观测到的 chi-square exceedances; f = 失败 refits; B = planned draws
```

在 `.01` 门上，仅 `p_U<.01` 才表示每种失败补全都拒绝，仅 `p_L>=.01` 才表示每种补全都不拒绝；区间跨门槛、有效 draw 少于冻结下限或 observed fit failure 均标为 inconclusive/abstain。诊断所用 bootstrap 尚未对 production 校准，因此即使 bracket 完全位于门槛一侧，`gof_gate_status` 仍为 `INCONCLUSIVE_UNCALIBRATED`。旧 scalar `p_U` 仅供保守描述性拒绝图保留；不能填入 production 的 `gof_p_min` 收据。production evidence adapter 的通用 `reference_summary['gof_p_min']` 仍需一个显式版本化 receipt，绑定 `p_L/p_U`、算法/协方差/窗口、source ID 与 calibration；本轮没有接入真实 reference gate。

图文数据流：

```text
same observed D04 fit + B planned bootstrap refits
  -> count e valid exceedances and f failed refits; retain B in denominator
  -> bracket [p_L,p_U]
  -> p_U<.01: all completions reject; p_L>=.01: all completions not rejected
  -> interval crosses .01 / too few valid / observed fit failed: INCONCLUSIVE
  -> even determinate synthetic bracket cannot pass uncalibrated production gate
```

[`d04_parametric_bootstrap_diagnostic.py`](d04_parametric_bootstrap_diagnostic.py) 与 [`d04_ar1_bootstrap_diagnostic.py`](d04_ar1_bootstrap_diagnostic.py) 的面板 CSV、协议与图注现区分 `p_U` 描述图和 completion decision；测试覆盖 `B=199,e=0,f=2 -> [.005,.015]`、`p_U=.01` 的严格边界、`p_L=.01`、draw 不足和 observed-fit failure 的完整分母。当前定向命令 `python -m pytest -q tests/test_optimize_d04_bootstrap_pvalue.py tests/test_optimize_d04_ar1_profile_rho.py tests/test_optimize_d04_raw_reference.py` 实际输出 **31 passed in 55.39s**；这些仍是 synthetic CPU diagnostic producer 的软件行为，不是 p 值校准或物理参考证据。

**D11 degree-4 operator perturbation。**令 `X=I+H/6`、`Y=I+H/12=(X+I)/2`，同一 exact Bernstein control vector变换为 `P4(X)=sum_(k=0)^4 a_k T_k(X)`。若 canonical/stored operators 在同一 Hilbert space/layout 上精确自伴，且两者都满足外部证得的 `||X||<=M`, `M>=1`，非交换恒等式

```text
T_k(A)-T_k(B)
 = U_(k-1)(A)(A-B)
   + 2 sum_(j=1..k-1) U_(k-1-j)(A)(A-B)T_j(B)
```

给出

```text
||Delta P4|| <= ||Delta H||/6 * sum_(k=1..4) |a_k| k U_(k-1)(M)
weights k U_(k-1)(M) = [1, 4M, 12M^2-3, 32M^3-16]
```

`M=1` 时权重回到 `k^2`。并行计算 `Y` 幂基 `sum c_j Y^j` 的合法界 `||Delta H||/12 * sum_(j=1..4) j|c_j|((M+1)/2)^(j-1)`，取两者较小者。新 [`d11_operator_perturbation.py`](d11_operator_perturbation.py) 在 stored binary64 controls 和实际 float Chebyshev 系数上用 `Fraction` 精确计算两种系数界，并把精确有理变换与 float transform 的单算符误差另行报告；该系数误差不包含在 canonical→stored 传递界中。合成对照 `b=(0,1,1,1,1), M=1` 给 Chebyshev/monomial Lipschitz 系数 `1/3` 与 `8/3`，即前者收紧 8 倍；`b=(0,0,0,0,1)` 两界相等。非交换 `2×2` 矩阵负控验证乘法顺序；`M=1.1` 的纯四次端点负控显示未经扩谱修正的 `k^2` 权重低估局部斜率。定向 `tests/test_optimize_d11_operator_perturbation.py` **8 passed**；`py_compile` 与 `git diff --check` 通过。

以上 D11 bound 仍以外部认证的 `delta_H`、common spectral `M`、same operator map/layout 和精确自伴性为输入；它不认证 canonical spatial-stout/kernel、真实 SU(3) provenance、link coverage、backend rounding 或 GPU cost。若 canonical 与 stored 路径使用不同的 coefficient bytes，还须按同一谱域给每个算符分别加 coefficient-conversion enclosure。当前 PR #6 worktree 完整 `python -m pytest -q tests` 为 **909 passed in 182.75s**；相关 `py_compile` 与 `git diff --check` 通过。该软件回归覆盖 D04 bracket、Wilson 一维外包和 D11 bound helper，不验证 GOF calibration、production source 或物理比较。D04/D06/D11 生产门继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；D06 的 bounded block-risk estimand、`r_star=10/9` 与 trainable-W 对同预算 SLSQP/degree-4 Chebyshev 两个对比不变。


### 2026-12-02 公共 archive 元数据筛查：D04 candidate-blind E-chain

为找 D04 合同所需的独立、candidate-blind S16T16 quenched Wilson κ=0.14 E-chain correlator package，核对了[JLDG/ILDG registry](https://www.jldg.org/ildg-data/)与[DESY Shared Lattices index](https://www.desy.de/user/projects/Lattice/SharedData.html)。JLDG 页面展示的可检索 datasets 为 full-QCD/improved-action 系列并要求 VO 访问；DESY 页面只列出附近的 quenched β=6.0、16³×24/16³×32 ensemble 元数据，且标注需确认数据可用。两处都没有给出本 D04 package 的 raw correlator bytes、升序 IDs、PP/A4P channel manifest、source hashes 或 split role。

文字流：registry metadata → no exact S16T16 / quenched Wilson / κ=.14 E-chain listed；historical β=6 index → Nt=24/32 metadata only; no candidate-blind correlator payload → matching D04 package screen planned/valid/failed/abstained = 2/0/0/2 → do not substitute paper means or neighboring geometry; D04 remains NOT_READY.

这是对这两个目录的有限筛查，不证明其它数据源不存在。没有获取 VO 数据或联系数据所有者；也没有新增生产输入分母。若未来获得 package，按上方冻结的 PP-even/A4P-odd 联合拟合与 failure denominator 接入，并另做独立 coverage/review；未经校准的 bootstrap bracket仍只作 diagnostic。


### 2026-12-02 exact-geometry 纯规范文献线索的 D04/D11 可用范围

再对照[Nakamura–Schierholz 原始论文](https://arxiv.org/abs/2106.11369)：报告的是 Wilson plaquette 纯 SU(3)、`β=6.0`、`16^4`；v4 记载 `16^4` 为 4,000 configs、`24^4/32^4` 各 5,000 configs。其[2025 后续论文](https://doi.org/10.1140/epjc/s10052-025-14743-4)把三个几何都写为 5,000 configs，且 Data Availability Statement 称无新数据。该 4,000/5,000 差异未解，不能作为 `N_E`、block 数、重复链数或独立性证据。公开论文页也没有交付 link bytes、配置 IDs/checksums 或 candidate-blind correlator split。

若未来找回并核验原始 links，该纯规范 ensemble **可能**成为重算 Wilson-valence `κ=0.14` PP-even/A4P-odd reference 的原料，也可成为 D11 算符回放的 gauge-source 候选；目前没有证据证明其 links、存储格式、BC、valence setup 或 RunSpec 与本合同一致。它不提供 D04 reference fit/coverage，也不提供 D11 canonical-kernel、逐 link SU(3)、paired three-arm risk/cost receipts；D06 不受该文献计数影响。文字流：`exact-geometry paper metadata -> raw links/IDs absent + count conflict -> no D04 correlator/reference or D11 source-bound run -> no production denominator change -> D04/D06/D11 remain NOT_READY/UNCERTIFIED`。


### 2026-12-02 JLDG QCDml facet 精确几何查询

我直接调用[JLDG Faceted Navigation](https://www.jldg.org/facetnavi/) 页面内嵌的 facet/query API，对 ensemble endpoint POST `size=16/16/16/16`，返回 **0 条 QCDml ensemble**；当前 size facet 也不列此几何。该结果把先前静态目录检查收紧为可复播的精确几何 query，但只适用于 JLDG facet catalog，不表示其他 archive 不存在。

文字流程：`JLDG size facet query (16/16/16/16) -> 0 QCDml ensembles -> no candidate-blind κ=.14 PP-even/A4P-odd correlator record in this catalog -> no raw bytes/IDs/correlator split -> D04 source intake unchanged at NOT_READY`。该查询无数据 payload；不新增 D04/D06/D11 分母。精确 `16^4,β=6.0` 纯规范文献仍只是潜在 gauge-source lead：找回 link package 后才能另行生成 valence correlators，并独立满足 reference calibration；D06 三臂配对和 D11 RunSpec/kernel/link receipts 也不由 facet 命中或论文配置数推出。


### 2026-12-02 NERSC benchmark lattice metadata screening

[NERSC 公共 MILC_lattices 目录](https://portal.nersc.gov/project/m888/apex/MILC_lattices/)确实列出 16⁴ 与 16³×32 `.chklat` 文件，但其 [README](https://portal.nersc.gov/project/m888/apex/MILC_lattices/README)称目录用于 Crossroads/NERSC-9 benchmark restart lattices。只读的 [16⁴](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x16.chklat.info) 与 [16³×32 metadata](https://portal.nersc.gov/project/m888/apex/MILC_lattices/16x16x16x32.chklat.info) 均报告 Symanzik gauge action + HISQ dynamical quark loops、β₁₁=6.3、2+1 flavors。

因此该公共目录不是合同要求的 quenched Wilson β=6.0 / κ=.14 E-chain；没有 candidate-blind PP-even/A4P-odd correlators、E split 或配置级 source receipt。虽然能做 unrelated restart/benchmark 用途，本轮不取二进制文件，也不把它转作 D04、D06 或 D11 production evidence。文字流：`directory name/geometry -> read info only -> action/flavor/beta mismatch -> exclude from Optimize source contract -> production denominators unchanged`。

### 2026-12-02 CCS/LQA 历史 CP-PACS 数据不满足 Optimize D04/D06/D11 输入合同

CCS 当前[数据库索引](https://www2.ccs.tsukuba.ac.jp/ccs/databases/index-e.html)把 Lattice QCD Archive 导向 JLDG。其[历史 LQA 报告](https://www2.ccs.tsukuba.ac.jp/projects/ILFTNet/kyoten06.pdf#page=39)的 Table 12 描述 CP-PACS N_f=2 full-QCD，RG-improved Iwasaki gauge + tadpole-improved clover quark；列出的 16³×32, β=1.95, c_SW=1.53 不是当前 Optimize 目标 S16T16, quenched Wilson β=6.0, κ=0.14。报告第 41 页的旧 archive screenshot 虽显示 LQA-ensemble-16 有 788 configurations，但没有把该标识和具体 QCDml 参数行绑定；不能依据数字 16 推断 16⁴，也不能把 788 当作独立 macroblocks。

因此它既不是 D04 所需的 candidate-blind E-chain PP-even/A4P-odd configuration-level correlators及 reference/coverage receipts，也不是 D06 三臂共用 macroblock 上 trainable-W、同预算 SLSQP、degree-4 Chebyshev 的 paired score/cost 数据，更不是 D11 的合同匹配 SU(3) link snapshot、degree-4 operator replay 和 source/kernel receipts。当前查询没有给出 QCDml XML/LFN、raw bytes、ordered IDs/checksums 或任务所需观测量。

文字流程：历史 LQA: ensemble-16 / 788 (参数未绑定) → CP-PACS N_f=2 Iwasaki/clover 元数据 → 与 quenched Wilson S16T16 κ=.14 不匹配 → 无 D04 correlators / D06 paired scores / D11 source bytes → task intake 1/0/0/1 → ABSTAIN。本次 metadata lead screen 1/1/0/0；Optimize 实际 D04/D06/D11 production denominators、paired solver/cost counts 均不变。维持 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。

下一位执行者不再重复检索旧 screenshot；只有当前 JLDG QCDml XML、可审 LFNs/许可和逐配置 manifest 能将某个 ensemble 绑定到 action/geometry/IDs 时才继续 source intake。否则回到已有纯规范 16⁴, β=6 raw-link lead；不得把 CP-PACS full-QCD 或公开论文均值移植成 D04/D06/D11 输入。

### 2026-12-02 JLDG 当前 CP-PACS 条目与 Optimize 合同交叉核对

[JLDG 当前 inventory](https://www.jldg.org/ildg-data/index.html)列出的七组数据均是 two-flavor 或 2+1-flavor full QCD。[CP-PACS N_f=2 页面](https://www.jldg.org/ildg-data/CPPACSconfig.html)给出 RG-improved gauge + mean-field improved clover、HMC 生成；β=1.95 对应 16³×32、c_SW=1.53，κ=.1400 的 series A/B 分别为 294/305 configs。旧 LQA screenshot 的 788 个计数没有与当前 QCDml/LFN 或这些 series 绑定。故该来源不是 quenched Wilson S16T16 / β=6 / κ=.14 candidate-blind D04 PP/A4P reference；它也没有 D06 三臂 paired score/cost 或 D11 目标 operator/source receipts。不得按 294+305 或 788 推导 independent macroblocks。

文字流程：JLDG 7 full-QCD datasets → CP-PACS β=1.95 / 16³×32 / κ=.1400 A/B → action/flavor/geometry mismatch → 无 D04 reference、D06 paired scores 或 D11 target source → intake 1/0/0/1；NOT_READY 与生产分母不变。


### 2026-12-02 Zenodo qcdML 记录对 Optimize D04/D11 输入的排除核验

直接读了 [Zenodo `ens_001`](https://zenodo.org/records/15018324) 与 [Zenodo `ens_004_selected`](https://zenodo.org/records/17494830) 的元数据。前者是 quenched、plaquette `beta=6.0`、`8^3×16`，页面 algorithm label 为 `SU(2) heat bath`，文件标注 22.6 GB / CC BY 4.0；后者是为 machine-learning purposes 选出的 quenched configurations，`16^3×32`、Wilson plaquette `beta=6.0`、HMC/OMF4，单一 tar 755,005,440 bytes，CC BY 4.0。Zenodo REST `rqcd qcdML` 查询在本次结果中识别到这两个 gauge-data 记录；没有下载 22.6-GB zip 或 755-MB tar。

两条记录都不能提供 D04 要求的 S16T16、`kappa=.14` PP-even/A4P-odd candidate-blind E-chain correlators：`ens_001` 空间体积不符，`ens_004_selected` 时间长度为 32 且记录明示为 selected ML subset；二者页面也都没有给出本合同的相关函数、ordered E-chain IDs、reference fit/covariance 或独立 coverage receipts。它们也不构成 D11 的 production-link/operator receipt：本轮没有捕获 link bytes、源/格式映射、reviewed canonical kernel 或全链统一 operator-error bounds。页面上的 license 与 file hash 仅是 archive metadata，不是内容读取或 source/operator certification。

文字流：`Zenodo beta6 quenched leads -> geometry/selection role mismatch or incomplete raw-byte intake -> no D04 candidate-blind valence E-reference -> no D11 same-source canonical-kernel/operator error receipt -> D04/D11 source intake=2/0/0/2 -> status unchanged`。metadata lead screen=`2/2/0/0`；source/operator package intake=`2/0/0/2`（planned/valid/failed/abstained）。

后续 agent 不重复下载这两个文件来“补齐” Optimize gate。只有当一个确切 S16T16 source 提供可审的 PP/A4P bytes、ordered IDs、candidate-blind split 与许可，或一个与 D11 RunSpec 匹配的 raw-link package 连同 reviewed kernel/source-map/error receipt 到位，才接入现有 readers。Optimize 仍保留 trainable-W 对同预算 SLSQP 与 degree-4 Chebyshev 两个比较、bounded block-risk estimand 和 `r_star=10/9`；真实 D04/D06/D11 evidence 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。
### 2026-12-02 D04 GOF gate：从单点近似 p 改为六拟合区间收据

D04 旧 adapter 把一个 gof_p_min 数值直接与 0.01 比较；原始 joint-fit reader 的 chi-square p 明确是 approximate GLS diagnostic，尚未做依赖感知或有限样本校准。已将 draft gate schema 改为六个固定 fit IDs（tmin2/3/4 × nstates2/3）的 p_lower/p_upper 区间，必须完整有序、端点满足 0 <= lower <= upper <= 1、六项最低 lower >= 0.01。Summary 绑定 GOF-calibration receipt 的 SHA-256；receipt schema 再绑定 fit_diagnostics、fit_map、calibration sample、coverage receipt、independence receipt 五项 source hashes，包含六个同序 fit-indexed intervals 和 canonical content digest。reader 在 captured snapshot / source path 中解析 strict JSON，遇重复 key、非有限值、缺 source、fit 顺序不匹配或 bytes/hash 不符时 fail closed。

文字流程：

```text
six frozen joint fits (tmin=2,3,4 × nstates=2,3)
  -> fit_diagnostics + frozen fit_map bytes
  -> independent calibration sample + coverage + independence receipts
  -> one GOF-calibration receipt binds all five source hashes and six p intervals
  -> summary repeats calibration ID/hash and is content-hash bound
  -> adapter checks all six p lower endpoints >= 0.01
  -> any missing/failed/abstained fit, invalid interval, stale hash, or p_lower < 0.01 -> ABSTAIN
  -> even a structurally valid receipt only advances to DRAFT; no physical certification
```

严格 JSON 解析还显式拒绝浮点 token `1e999` 被 Python 解成 `inf` 的路径；普通 source-root 与 immutable `SourceByteSnapshot` 共用校验，并有双入口负控。`python -m pytest -q tests/test_optimize_evidence_adapter.py tests/test_optimize_snapshot_reader.py` **38 passed**。这只证明解析器拒绝该非有限数值，不是 GOF calibration 覆盖率证据。

adapter 的 hash 和结构检查无法证明校准覆盖率真的成立、校准样本的来源/独立性真实、或 reviewer 声明可信；synthetic fixture 明确使用 unreviewed 方法标签，只用于检验 contract。当前没有生产 E-chain、GOF calibration bytes 或独立覆盖率报告，因此 D04 仍 NOT_READY/UNCERTIFIED、physical_score=null。下一步不是再造六个模拟 p 值，而是给独立 reviewer 核准一个在未知协方差估计、block dependence、窗口/模型筛选下覆盖正确的 calibration procedure；该程序须对完整 refit pipeline 做外部 null coverage，报告每 fit 的计划/有效/失败/弃权分母及同时区间，并可重算绑定于 observed fit diagnostics 的六个 p brackets。若无法证明所选方法对目标 null 的校准覆盖，就保持 D04 ABSTAIN。

### 2026-12-02 D06 objective/gradient call-budget 收据接入 immutable snapshot reader

仅有 `CostLedger COMPLETE` 不能推出每臂满足同预算。现在 [`d06_budget_receipt.py`](d06_budget_receipt.py) 提供严格 JSON/event replay reader，并已接入 [`source_reader.py`](source_reader.py)：三条 route snapshot 必须绑定相同的 `budget_receipt` bytes 与 reviewer receipt；调用方必须提供合同冻结的 expected RunSpec SHA-256；reader 回放 event 数、核对 native objective/gradient counts、每臂限制 `<=160`，并分别报告预算检查与 solver `run_status`。event 顺序必须从 0 连续；`run_id`、`start_id`、`event_id` 跨三臂唯一；`setup/training/solve/selection/failure_recovery` 全计入；有限差分 probe 每次计作 objective call；每臂恰有一个 start/run。预算通过仅表示日志内回放计数不超限，不表示 optimizer 成功或物理结果有效。

合同同步位于 [`research_contract_v1.json`](research_contract_v1.json) 与 [`contract.py`](contract.py)：明确每臂 scope、receipt schema、计数单位、phase、finite-difference、native counter 和 restart policy。`draft_plan.py` 现在 hash-bind reader module 并将仍缺的 RunSpec-bound production receipt 列为未建立项。D11 source audit 保留原 [`20261201_v3`](d11_operator_contract_audit_20261201_v3/) 审计快照，并新增 [`20261202_v1`](d11_operator_contract_audit_20261202_v1/) 绑定新合同/builder 哈希；`9 valid / 0 failed / 2 abstained` 物理义务分母未变。

合成测试覆盖恰好 160 通过、161 失败、finite-difference 计数、三臂身份冲突/重复事件、畸形枚举与 JSON、native counter 不一致、缺 expected RunSpec、合同 cap/schema 同步，以及 solver `failed` 与预算状态分开记录。定向 D06/contract/D11/draft suite **30 passed**。新回归不读取生产、sealed 或 GPU 数据，不改变 trainable-W / 同预算 SLSQP / degree-4 Chebyshev 比较、bounded block-risk estimand 或 `r_star=10/9`。

下一步生产执行端需从实际 objective/gradient callback 原位写不可变 event log，并从 optimizer 原生计数器生成可交叉核对的 totals；冻结 worker 输入和 RunSpec 后由独立 reviewer 绑定 receipt。当前测试 fixture 可以任意自报一致的事件，因此未证明生产日志完整或 reviewer 独立；`RunSpec SHA`、instance/seed manifests、真实 per-arm run、失败样本和 hardware/cost ledger 仍不存在。D06/D04/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。最终在该 checkout 执行 `python -m pytest -q tests/test_optimize_*.py --tb=short`，结果 **368 passed in 110.40 s**；这是 CPU 软件回归，不构成生产或物理证据。


### 2026-12-02 Optimize 共享谱形外包与局域 learned-smear 条件

- 【理论定义】D04 以候选盲 E-chain 的 PP-even/A4P-odd Joint Fit 给出共享 ground mass 和参考形状。沿用六个拟合 ID、各 $p_L\ge.01$、5% 相对质量误差、2.5 paired SE 位移及无边界命中的冻结门。若 D06 需要总体基态参考，由已过门的 D04 构造含有跨时相关的参考集合，并另登记谱截断的 deterministic discrepancy。单个 GOF 收据、六窗一致性和 $m_0$ 标准误分别保留原有合同含义。
- 【理论定义】D06 保留 trainable-$W$ 对 same-budget SLSQP 和 fixed degree-4 Chebyshev 的两个对比，$r_*=10/9$，三臂同一 planned macroblock 分母及已声明失败臂的最大 bounded loss。原始风险比、bounded simultaneous bounds 和 bounded decision-only IUT 的错误预算按各自合同登记。条件 snapshot 路线继续以事前固定的 $\hat f_0$ 定义风险。对总体基态 reference 路线，可把一次覆盖的形状集合写为 $F_0=\bigcup_k B_k$ 的向外外包，以保留多时间点的耦合信息。例如若冻结参考为未重标度的周期 PP 基函数 $f_0(t;m)=e^{-mt}+e^{-m(N_t-t)}$，对包含真实 $m$ 的已覆盖区间作确定性子区间划分，每段以解析端点计算四时 $f_0$ 区间并向外乘上该段的已审 discrepancy。对每个 $B_k$ 用共同 reference 的 aggregate reducer 得 $\ell_j(B_k)$，则 $\min_k\ell_j(B_k)$ 仍是全形状族的合法外下界。固定真 $f_0$ 只落在覆盖事件中的至少一段，各段无需另作 Bonferroni。正分母 witness 必须覆盖整个并集，可使用各段非负风险下界的最小值。所有段需完整覆盖，未评估段使用原外包或弃权。
- 【假设】上述外包应用于 q-only 冻结扰动，即 $C_\theta$、training amplitude 和 failure mask 遍历 reference 时固定。若 reference 改变训练、选择、复用的协方差或 mask，则须把对应变化写入新估计器及 source receipt。周期 PP 公式只适用于 D04 exporter 明确采用的归一化；若以锚点时刻 $t_0$ 重标度为 $f(t;m)/f(t_0;m)$，其对 $m$ 的对数导数为 $d_t\tanh(md_t)-d_{t_0}\tanh(md_{t_0})$、其中 $d_t=|N_t/2-t|$，对固定 $t,t_0$ 在 $m>0$ 的符号由 $d_t-d_{t_0}$ 决定，可用实际归一化函数的端点给出区间。锚点重标度本身不必破坏 q-only 路线；只有随参考变化而重拟合的分子、振幅、协方差、选择或 failure map 才要求把相应拟合量纳入联合 set，否则弃权。
- 【理论定义】局域学习算符候选可用谱算符和非负对角控制的对称夹积。对 $Y=I+H/12$、$B_i(Y)=\binom4iY^i(I-Y)^{4-i}$ 和各 site 的 gauge-invariant 实系数乘法算符 $0\preceq D_i(U)\preceq I$，定义
  $$
  P_U=\sum_{i=0}^4 B_i(Y)^{1/2}D_i(U)B_i(Y)^{1/2}.
  $$
  由每项位于 $[0,B_i(Y)]$ 及 $\sum_i B_i(Y)=I$，得 $0\preceq P_U\preceq I$；若 $D_i(U)=b_i I$，精确回到固定 Bernstein 谱核。选择 $D_4=I$ 还可保持 $H=0$ 模的端点归一化（该模存在时）。局域 gauge 变换下 $H$ 按 site-color unitary 共轭，gauge-invariant $D_i$ 与该变换相容，因而整个 $G^2P_U G^2$ 协变并在理想酉链接上保持 $0\preceq G^2P_U G^2\preceq1.6^4I$。位置相关控制的单调谱响应与有界 degree-4 执行成本仍无此推导保证；该算符只列为机制诊断候选，沿用当前三臂身份。
- 【由现有合成证据支持】[D06 reference reader](d06_reference_f0_source_reader_20261202_v1/README.md) 已检查共同 reference、四时 joint coverage 字段、数值误差的全盒绑定及独立性声明的合成输入；周期质量子区间的外盒并集 reducer 已实现并见下方诊断，但尚未接入 immutable source reader / gate。D11 的局域平方根 Bernstein 夹积现已实现小格点 dense CPU mechanism check，证据和严格边界见下方 `local_learned_smear_cpu_20261202_v1` 记录。当前预算 receipt 的 160/161、finite-difference、失败运行和 native counters 负控见本节之前的 budget reader 记录。
- 【理论定义】诊断先以 fixed bytes 构造 `mass_subinterval, t, f0_lo, f0_hi, discrepancy_lo, discrepancy_hi, q, arm, block_id, solver_status`，将单大盒与覆盖并集的 contrast 下界、denominator witness 及阈值同图绘制。再对小周期格点输出各 $B_i$、$P_U$、$G^2P_U G^2$ 的极端本征值、协变残差、与常量控制强基线的差及 matrix-free 代价。负控覆盖漏掉端段、错误 normalization、仅 pointwise 的数值误差界、改变 reference 后重训，以及 $D=\mathrm{diag}(1,0), B=\frac12\begin{psmallmatrix}1&1\\1&1\end{psmallmatrix}$ 时 $(DB+BD)/2$ 的负行列式。后一反例约束局域控制的算符乘法顺序。三臂图另外保留 160-call 的阶段回放、setup/training/solve/inference/I/O/recovery 实测时间及 planned/valid/failed/abstained。
- 【需生产验证】D04 缺真实候选盲 E bytes、六拟合依赖感知/有限样本 GOF 校准、跨时覆盖及谱失配收据。D06 缺获准的独立 reference 与 score 链及生产 q 矩阵、依赖/TV、整个 reference set 的数值误差、真实 paired RunSpec/instance/seed 和同精度残差/硬件成本收据。D11 缺 RunSpec-bound spatial links、SU(3) 来源及 outward 算术收据、独立算符审阅。局域候选的 gauge feature、平方根近似实现/成本、独立 held-out 泛化与生产资源授权也待验证。任何新 arm 或确认性路径替换需要事前版本化及相应授权；状态维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`，封存数据关闭。

### 2026-12-02 D11 局域 plaquette 控制 Bernstein 夹积 CPU 机制检查

将上节理论候选落为 [`local_learned_smear.py`](local_learned_smear.py)、[`local_learned_smear_diagnostic.py`](local_learned_smear_diagnostic.py) 与 [`local_learned_smear_cpu_20261202_v1/`](local_learned_smear_cpu_20261202_v1/)。对周期 `2^3` 随机合成 SU(3) links，以每站三平面 normalized real plaquette trace 均值为 gauge-invariant feature，四个事前固定的 sigmoid 映射给出 `D0..D3`，`D4=I`。在 `Y=I+H/12` 上用 dense Hermitian eigendecomposition 形成 degree-4 `B_i(Y)` 和平方根，计算 `P_U=Σ sqrt(B_i) D_i sqrt(B_i)`；另算 `G²P_UG²`，其中 `G=0.4I+1.2Y`。系数只用于展示机制，未训练、未与物理 loss 联接。

样本诊断中 `P_U` 本征值范围为 `[0.406411, 0.726290]`，`G²P_UG²` 为 `[0.058777, 2.661948]`，低于该例理论上界 `1.6^4=6.5536`。随机局域 SU(3) 变换下 `Y/P/G²PG²` Frobenius 协变残差分别为 `1.17e-15 / 1.06e-14 / 2.02e-14`，plaquette-control 最大变化 `1.11e-16`；合成 links 的最大 `||U†U-I||₂=1.40e-15`、`|det U-1|=8.20e-16`。局域算符与同均值常系数算符的谱范数差为 `0.00394695`，与固定 degree-4 baseline 的差为 `0.231152`；这些是算符差异，不是目标改善或优越性。未夹积的 `$\frac12(DB+BD)$` 负控最小本征值 `−0.103553`、行列式 `−0.0625`，符合 TODO 中的非正性反例。

图文流程：`随机 SU(3) links -> local plaquette feature -> bounded D_i + D4=I -> dense B_i/sqrt(B_i) -> P eigenvalues in [0,1] -> random site gauge transform -> covariance residuals -> compare local / mean-matched / fixed controls -> anticommutator negative control`。计划/有效/失败/弃权 `1/1/0/0` 只计一个合成机制样本。`python -m pytest -q tests/test_optimize_local_learned_smear.py --tb=short` **9 passed**。

【后续进展见本文件末尾的 D11 matrix-free 诊断】这项工作先落地正性/规范协变候选的 float64 toy 检查；当时 dense eigendecomposition 尚无 matrix-free 成本图。该缺口现已用 Bernstein 多项式 de Casteljau recurrence 做了 CPU toy 对照，但没有 outward rounding 收据；`D_i` 学习/held-out 泛化、位置相关控制的单调谱响应、生产 SU(3) provenance、D11 source/kernel error budget、same-budget solver 与 GPU 均未验证。它未增加 D06 comparison arm，不改变 trainable-`W` 对 same-budget SLSQP 和 degree-4 Chebyshev 的比较。D06 `F0=∪B_k` mass-subinterval outer reducer 已另行实现并作合成图文诊断；真实 coverage 仍未闭合，而下文已将 `math.exp` 换成 Decimal/dyadic outward arithmetic 并接入 union reader。生产 gates 未通过前维持 Optimize/D11 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 D06 周期 PP 质量区间的联合 F0 外盒并集

【实现前状态，已由下文 outward-arithmetic/immutable-reader 一节更新】新增 [`d06_reference_f0_union.py`](d06_reference_f0_union.py)、[`d06_reference_f0_union_diagnostic.py`](d06_reference_f0_union_diagnostic.py)、[`test_optimize_d06_reference_f0_union.py`](../../tests/test_optimize_d06_reference_f0_union.py) 与 [`d06_reference_f0_union_20261202_v1/`](d06_reference_f0_union_20261202_v1/)。在假设周期 PP 形状未逐时重标度且 $m>0$ 时，$f_0(t;m)=e^{-mt}+e^{-m(N_t-t)}$ 对 $m$ 单调递减。将被覆盖的质量区间切成相邻子区间，每段映射为四时正的乘性 scale box，再乘独立给定的 discrepancy intervals；每个 box 用现有 exact shared-reference `Fraction` reducer 计算两项 bounded contrast，最后对所有 box 取最小值。因 box 并集覆盖曲线族，union 最小值是保守下界；相邻质量分箱加密只会缩小覆盖集合。分母 witness 也对各箱逐块取最小，避免用单箱点值替代全并集。

合成诊断固定 `N_t=16`、`t=(2,3,4,5)`、$m∈[0.1,0.3]$、逐时 discrepancy `[0.98,1.02]` 及 `seed=313` 的 6×3×4 `q` 阵列。对 `K=1,2,4,8,16,32` 个质量子区间，最大逐段 scale-box 宽度随 K 增加而下降；在 `K=32` 时 `t=2,3,4,5` 分别为 `0.099609,0.120147,0.141484,0.161981`。对应 SLSQP 与 degree-4 Chebyshev 最不利 contrast 下界分别从单一 hull 的 `−0.223133/−0.238078` 收紧到 `−0.129688/−0.152695`，仍都低于零，故这组例子始终不通过。32 箱上对 201 个质量点和每时 discrepancy 两端的覆盖检查通过。图右展示分箱宽度下降；图左并列两项 contrast 与零线，避免把收紧误读成统计 GO。

文字流程：`synthetic m interval -> periodic PP shape -> per-segment positive scale boxes × discrepancy -> exact shared-reference contrast per box -> min over union -> compare with coarse four-time product hull -> both synthetic lower bounds remain <0 -> abstain`。分箱计划/有效/失败/弃权 `63/63/0/0`；物理输入分母 `1/0/0/1`。`python -m pytest -q tests/test_optimize_d06_reference_f0_union.py --tb=short` **5 passed**，含覆盖曲线、union-min 和嵌套分箱 refinement 单调性。**本段之后续更新 supersede**：reader/gate integration 与 rigorous outward arithmetic 已完成；`alpha_reference=0.01` 仍只是协议预算默认值，本合成诊断没有赚得它。

**下一执行者：**如果 D04 真实 joint mass set 可由已覆盖区间表示，先让 reviewer 冻结 PP 归一化和 discrepancy 的独立依据，再对 `exp`、除法、乘积做向外舍入或有证明的区间函数；增加端点覆盖/overflow/质量非正/重标度负控。随后把 union-box IDs、box coverage 证明、源 hashes 和 whole-union `epsilon_num` receipt 纳入 immutable transaction，并让 decision gate 使用最不利 union reducer；漏掉任何质量子区间、receipt 失效或总下界不为正均保留 `ABSTAIN`。真实 joint F0 coverage、model envelope、independence、Markov/TV 仍缺时保持 Optimize `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-02 D06 周期 PP 区间的定向算术与 finite-union immutable reader

完成上一节里可在 CPU 上封闭的两项工作。`d06_reference_f0_union.py` 将 finite-mass subinterval 的周期 PP scale 算术改为：binary64 mass/reference/discrepancy 端点先作为 exact dyadic `Fraction`；`exp(-mt)` 在 120-digit `Decimal` nearest 下计算，并用 `next_minus/next_plus` 扩成相邻 Decimal enclosure；周期两项求和、正比值和 discrepancy 乘积按 `ROUND_FLOOR/ROUND_CEILING` 传播；回到 binary64 时再逐端点 outward。Python 3.13 文档明确 `Decimal.exp()` correctly rounded；见 [Decimal.exp](https://docs.python.org/3.13/library/decimal.html#decimal.Decimal.exp)。新增 `multiply_positive_scale_intervals_outward()` 对 statistical box 与 deterministic discrepancy 的 endpoint 乘积使用精确有理数，并对 underflow-to-zero 或 overflow fail closed。该结果是所声明 float 输入上的数值 enclosure，不认证输入 coverage 或物理 PP 模型。

又把 correlated `F0` 外包接入已有 `f0_box_iut` immutable route：既有单个 v1 product box 保持兼容；新增 `optimize-d06-joint-f0-union-confidence-set-v1`，捕获顺序化 `box_id` 与每个四时正 product box、joint-union coverage scope、`alpha_miss<=.01`、reference snapshot/D04 validation hashes、candidate-blind 与同一 reviewer hash。reader 对最多 256 个唯一 box IDs 严格校验正有限 4×2 bounds，并把 model discrepancy 以 exact-dyadic outward product 逐 box 合入。numerical receipt 必须使用 `each_arm_each_paired_macroblock_score_uniform_over_combined_f0_union`，并绑定整份 confidence-set bytes、三臂 score maps/matrix、reducer、reader 与 review hashes；这些结构校验本身不证明 box union 真覆盖。

新增 `reference_union_robust_iut_decision()`：对每个 box 求 exact shared-reference contrast/风险下界，再对所有 box 取最不利值；正分母要求**同一个计划 macroblock**在每个 box 内都高于误差上界。条件于独立 reference，真实 $f_0$ 固定且落在至少一个已覆盖 box 中；最不利经验下界只扣一次 fixed-null Markov 半径。因此 box 数不进入 alpha 乘数，保留 `.01 + (.04-TV) + TV = .05` 与 IUT comparator multiplicity 1。test-only 两盒 pass 与 duplicate-ID fail-closed 已接入三 route immutable snapshot adapter；reader 报告 box IDs 和“one fixed-null Markov radius”规则。不得将各 box 的 coverage miss 或 source set miss 重复扣除，也不得用参考链依赖于 score chain 的事后 boxes。

图文诊断见 [`d06_reference_f0_union_outward_20261202_v1/`](d06_reference_f0_union_outward_20261202_v1/)；左图给出 1→32 个 mass boxes 下 SLSQP / degree-4 Chebyshev 最不利对比下界（32 boxes 仍为 `−0.129688/−0.152695`，两者都未过零），右图给出四时最大 box 宽度的单调收紧。32-box 数值 coverage cross-check 用 240-digit Decimal 对 201 个质量点、四个时刻及 discrepancy 两端计算，全部落在盒内；这只核验几何和算术。reader 及其 adapter 的定向回归为 **46 passed in 13.52 s**，覆盖 Decimal oracle、最小 subnormal mass、乘积溢出、两盒 exact pass、单盒 union JSON 序列化、alpha ledger 不随 box 数变化、disjoint-witness 弃权、重复 box ID 拒绝与旧单盒 schema 兼容；随后完整 `python -m pytest -q tests/test_optimize_*.py --tb=short` **390 passed in 120.83 s**。当前 Optimize/D06 状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

文字流：

```text
D04-reviewed joint F0 confidence bytes (one box or finite union)
 -> unique ordered box IDs + positive four-time bounds + alpha_miss <= .01
 -> exact-dyadic outward deterministic discrepancy product for each box
 -> uniform epsilon_num receipt bound over the entire union
 -> exact shared-reference contrast per box -> minimum over the union
 -> same planned block must witness positive denominator in every box
 -> one fixed-null Markov radius + one path-TV event (no per-box alpha)
 -> immutable three-route hash gate -> DRAFT or ABSTAIN
```

### D06 union-IUT 理论与聚合输出审计补充

按 Paulin corrected arXiv v5 的 Theorem 3.11 / Eq. (3.25) 核对 stationary 非可逆 Markov Bernstein radius；本项目非平稳修正另由冻结的 scored-path total-variation 上界处理，不能把它误记为每箱 alpha，也不能把 chi-square 初始分布结果当作 path-TV receipt。令 $U=\cup_k B_k$，$A=\{f_0^\star\in U\}$，并令 $H$ 表示在 scored chain 取样前已固定的 score maps、训练参数、failure rule、样本量、完整块日程和 gap/TV 论证。在 $A$ 上，对每个 comparator，union 经验下界不超过固定真 $f_0^\star$ 下的经验对比；若任一真实总体对比 $\mu_j\le0$，两个对比同时通过必蕴含该固定零假设穿过同一 Markov 半径。因此 `alpha_markov=0.04-TV` 不随箱数或两个 IUT 分量数再分配；joint F0 miss `0.01` 与完整 scored-path TV `TV` 各只计一次，总预算为 `.01 + (.04-TV) + TV = .05`。该结论要求把链界定理条件应用于给定 $H$ 后的 scored-chain law；仅有 E-chain 与 score-chain 不同的 hash/ID，或独立 candidate-blind F0 receipt，不能证明候选和 score map 未用 scored outcomes 选择。数值误差、模型 discrepancy、coverage 或 gap/TV receipt 若只是以额外失效概率成立，也须再从同一总预算扣除；只有经证明的确定性界不引入此项概率预算。

**适应性选择负控描述：** 对 $N$ 个独立 scored blocks，构造 $K=2^N$ 个 W score maps。每个固定 map 在每块取 loss `0.1/0.8`，边际概率各半；固定基线 loss 为 `0.5`。于是每个预先固定 W 的总体对比都是 `$0.5-(10/9)\times0.45=0`。若根据同一批 scored blocks 选择全取 `0.1` 的 map，则事件概率为 `$1-(1-2^{-N})^{2^N}\to1-e^{-1}\simeq0.632`，观察对比却变成 `$0.5-(10/9)\times0.1=0.3889`，且 W denominator 为正。N 足够大时固定-map半径趋小，独立 F0 reference 也无法修复这种择优偏差。因此 future reader 必须证明 map/training/failure/schedule 预先冻结，或另做独立训练/选择样本分割并对训练随机性条件化；否则 `ABSTAIN`。

实现复核修复了 union 结果字典自引用导致 JSON 无法序列化的问题；单盒 union 现在同样走 aggregate route，几何和见证字段与 union reader 一致。摘要中的经验对比、W-risk、逐块下界都取全箱最小值，并移除无法代表整个 union 的顶层单盒范围。旧 crossed-box fixture 曾要求各盒 witness IDs 相交，因而在两盒各有正分母 witness、但 IDs 不同的情况下弃权；该要求在 2026-12-03 后续理论复核中被放宽为“每盒各有一个 uniform witness，ID 可因盒而异”，见本文件末节。默认 source snapshot 将 union reducer、immutable source reader、evidence adapter 和相关测试纳入哈希/快照。

文字流程（分母细化前）：`冻结 score/design H -> 验证 E-chain 的联合 U 覆盖 -> 逐箱固定真零假设经验下界 -> union 取最小 -> 一次 stationary Markov radius -> 一次 full-path TV 修正 -> 每箱正分母 witness -> release/abstain`。理论源：Paulin, *Concentration inequalities for Markov chains by Marton couplings and spectral methods*, corrected arXiv v5, Theorem 3.11；[原文](https://arxiv.org/html/1212.2015v5#Thm3.11)。该文支持固定 stationary chain 上 bounded Markov-sum concentration；candidate-blind、score-map freeze、F0 coverage、模型误差和完整路径 TV 仍由本项目独立证据建立。

**下一执行者：**在生产 reader gate 前冻结上列 $H$ 字段并验证 scored chain 的条件链律。取得真实 D04 联合质量覆盖 bytes、真实 discrepancy bounds、全并集 uniform `epsilon_num` 以及独立 reviewer/lineage 证据后，才允许由 `DRAFT` 进入更高状态。缺其中任一项，保持 `NOT_READY/UNCERTIFIED`、`physical_score=null` 和 sealed input closure；不把代码机制测试当成生产证据。

### 2026-12-03 D06 F0-union 每盒独立 block witness：理论细化与 crossed-box 诊断

复核 union 正分母门后，移除了不必要的“所有 F0 盒必须共享同一个 witness block”条件。设已独立覆盖的 $U=\cup_k B_k$，真实 $f_0^\star$ 在参考链之后固定且属于某个 $B_{k^\star}$。对每个盒要求存在一个计划 block $b_k$，使现有 exact blockwise reducer 给出
$$
\inf_{f_0\in B_k} X_{W,b_k}(f_0) > \epsilon_{num},\qquad X_{W,b}(f_0)\ge0.
$$
则对包含 $f_0^\star$ 的 $B_{k^\star}$，它自己的 witness 满足 $X_{W,b_{k^\star}}(f_0^\star)>\epsilon_{num}$。固定零风险原假设 $E[X_W(f_0^\star)]=0$ 与非负性意味着平稳分布支撑上的每个该类损失几乎处处为零；观察到该正 block 与零风险矛盾。witness ID 可随盒变化。要求**每一盒**有 witness 是保守充分条件；只检查某一个盒不够，因为实际覆盖盒未知。条件于整条 scored path 的 TV 事件仍只扣一次，Markov/IUT 半径和两个比较臂的 alpha 规则不变。这比同 ID 交集条件弱，且没有用风险区间替代正分母决策。

实现改为逐盒保留 witness block IDs、共同 IDs（仅审计）与 `witness_identity_may_vary_by_box=true`；reader 仍只在每盒都有 uniform witness 且两项 contrast 均通过时接受。新 crossed-box 图文诊断 [`d06_union_denominator_witness_20261203_v1/`](d06_union_denominator_witness_20261203_v1/) 左图显示 2,000 blocks 中 `crossed-a` 只在前半有正下界、`crossed-b` 只在后半有正下界，IDs 完全不相交；两臂 IUT 下界均为 `0.4731045`，union 作为条件机制测试通过。中图负控令第二盒无 witness，仍返回 `ABSTAIN`；右图给出逐盒覆盖到 fixed-null 论证的流程。方法分母：情景 `2/2/0/0`，正常案例 boxes `2/2/0/0`，缺 witness 负控 boxes `2/1/0/1`，每情景 2,000 synthetic macroblocks，物理证据 `1/0/0/1`。这不是 Markov coverage simulation；receipt digest 为占位值、`gamma_ps_lower=1` 与 `TV=0` 仅用于测试 reducer wiring。

![F0 union 每盒 witness 可对应不同 macroblock](d06_union_denominator_witness_20261203_v1/boxwise_denominator_witnesses.png)

文字流程：`candidate-blind covered F0 union -> 每个 box 找任一对整个 box 都为正的 W-block 下界 -> 真 f0 固定于至少一个已覆盖 box -> 该 box witness 排除固定零风险 -> 一次 Markov 半径 + 一次 TV -> 两个 IUT contrast -> pass；任一 box 无 witness 则 abstain`。定向 reducer 测试 **10 passed**；之后还需跑 source-reader/evidence-adapter 相关回归。该改动不关闭真实 D04 joint F0 coverage、dependency/TV、whole-union `epsilon_num`、reviewer/source lineage 与训练冻结条件；Optimize 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

**下一位执行者：**先取得真实 candidate-blind D04 joint mass/F0 confidence bytes及可审的 box-union coverage argument，证明所有质量分箱不漏端段、使用与 D04 exporter 一致的 PP normalization 和时间点，并独立审阅模型 discrepancy；不可把本节 synthetic 32-box cross-check 当 coverage receipt。再产生绑定完整 union bytes 的 whole-union `epsilon_num` 与 reference/score 链独立性审阅，实测 reader 输出各 box 最不利 contrast、统一分母 witness 与误差预算。若只是锚点重标度，则按前述导数检查单调方向并用端点外包；若拟合 numerator/amplitude/covariance/selection/failure map 随 F0 变化，则把这些量纳入联合 set 或直接 abstain。任一 coverage/source/reviewer/positive denominator/Markov-TV 条件缺失时继续 `ABSTAIN`；不开放 sealed inputs，也不改变 Optimize 的 bounded block-risk 两个主对比。

### 2026-12-02 D11 matrix-free Bernstein 平方根误差与工作量诊断

新增 [`local_learned_smear_matrix_free.py`](local_learned_smear_matrix_free.py)、[`local_learned_smear_matrix_free_diagnostic.py`](local_learned_smear_matrix_free_diagnostic.py)、[`test_optimize_local_learned_smear_matrix_free.py`](../../tests/test_optimize_local_learned_smear_matrix_free.py) 和 [`local_learned_smear_matrix_free_cpu_20261202_v1/`](local_learned_smear_matrix_free_cpu_20261202_v1/)。对标量根采用 Bernstein 多项式 $b_d(x)=\sum_{k=0}^d\sqrt{k/d}\binom dkx^k(1-x)^{d-k}=E[\sqrt{K/d}]$，$K\sim Binomial(d,x)$。由 Jensen，$0\le b_d(x)\le\sqrt x$，且 $b_d(0)=0,b_d(1)=1$。在 $x\le1/(2d)$ 用误差 $\le\sqrt{x}$，在 $x>1/(2d)$ 用平方根切线余项 $\sqrt{x}-b_d(x)\le(1-x)/(2d\sqrt{x})$，得全区间保守界 $\delta_d\le1/\sqrt{2d}$；代码用整数平方根构造该界的有理向上近似。

令 $R_i=b_d(B_i(Y))$，精确算术下 $0\preceq R_i\preceq\sqrt{B_i}$；故 $0\preceq R_iD_iR_i\preceq B_i$，求和仍 $0\preceq P_d\preceq I$，且若 $Y=I,D_4=I$ 则端点保持精确。每项误差 $\|R_iD_iR_i-\sqrt{B_i}D_i\sqrt{B_i}\|\le2\delta_d$，故 $\|P_d-P\|_2\le10\delta_d$；Gaussian sandwich 再乘 $1.6^4$。de Casteljau recurrence 每个 $\sqrt{B_i}$ action 需要 $2d(d+1)$ 次 $Y$ 应用；五个 $D_i$ 的左右夹积合为每次 $P$-vector `20d(d+1)` 次，`G^2P_dG^2` 再加 4 次。这个可证明的 positivity route 保持端点，但简单版本的成本是二次增长。

图见 [`sqrt_error_and_cost.png`](local_learned_smear_matrix_free_cpu_20261202_v1/sqrt_error_and_cost.png)。在与 dense eigensolver 相同的 synthetic `2^3` SU(3) `Y` 和 site controls 上，degree `1,2,4,8,16,32,64` 的实测 $\|P_d-P\|_2$ 为 `0.430607, 0.301849, 0.190980, 0.103563, 0.051093, 0.024185, 0.011616`；每向量 `Y` 应用次数为 `40,120,400,1440,5440,21120,83200`。到 degree 64，toy operator error 已约 1.16%，但成本为每个 smear-vector 83,200 次 `Y` 应用；uniform theorem 上界仍为 0.884，显示当前通用误差界较松。图右为二次成本曲线；图左并列实测误差与保守界。`python -m pytest -q tests/test_optimize_local_learned_smear_matrix_free.py --tb=short` **4 passed**，覆盖 scalar 下界/误差、正收缩、Gaussian 上界、端点及 Y-call 计数。该诊断的 NumPy recurrence 采用普通 float64/complex128，哈希快照不等于 outward numerical proof；秒数来自 dense multi-RHS toy，不能外推 GPU 或 stencil 性能。`physical_score=null`，没有改 D06 三臂或 Optimize 强基线。

文字流程：`synthetic SU(3) links -> same Y and local D_i -> dense exact sqrt baseline -> matrix-free Bernstein/de Casteljau R_i -> P_d and G²P_dG² -> compare spectral/error + count Y actions -> error/cost plot`。D11 定向回归 **4 passed in 1.47 s**；连同本轮 D06 finite-union 修复和该 D11 toy 的完整 `python -m pytest -q tests/test_optimize_*.py --tb=short` **394 passed in 123.20 s**。上述二次算法缺口已由下方 Clenshaw CPU 候选推进；生产边界仍需 source-bound SU(3) links、outward rounding/`epsilon_num` receipt、独立 held-out 学习效果、matched same-budget SLSQP 与 degree-4 Chebyshev、授权的 GPU 运行。任何未给出可审 source/error contract 的实现保持 mechanism-only 与 `NOT_READY/UNCERTIFIED`。

### 2026-12-02 D11 Bernstein 平方根的 O(d) Chebyshev-Clenshaw CPU 候选

将上节保留的二次工作量边界推进到 [`local_learned_smear_clenshaw.py`](local_learned_smear_clenshaw.py)。新候选在构造阶段用 `Fraction` 精确生成有理控制点 `floor(10^24 sqrt(k/d))/10^24`，并将同一 Bernstein 多项式精确转换到 `T_k(2x-1)` 基底；运行时用 Chebyshev-Clenshaw 对每个 `B_i(Y)` 做 `d` 次算符作用。精确多项式仍满足 `0<=p(x)<=sqrt(x)`、`p(0)=0`、`p(1)=1`；报告另给系数转换到 float 的 `$L_1$` 向上界。这个误差界不含 Clenshaw recurrence、内层 `Y` kernel、GPU fused operations 或 reduction 的运行时舍入。

同一合成 `2^3` SU(3) links / site-control fixture 的诊断见 [`local_learned_smear_clenshaw_cpu_20261203_v1/`](local_learned_smear_clenshaw_cpu_20261203_v1/)，其 README、协议、summary、度数表与 source/artifact hashes 同目录保存。理论调用数为每个 `sqrt(B_i)` vector `4d` 次 Y，每个 P vector 十次根作用即 `40d`；de Casteljau 为 `20d(d+1)`。在 `d=64`，调用数从 `83,200` 降到 `2,560`，少 `32.5` 倍；该阶的 Chebyshev 系数 `$L_1=1.26333`，系数转换 roundoff 上界约 `$5.4e-17`，相对 dense exact-sqrt P 的实测 operator error 为 `0.0116159`。测试样本上 Clenshaw P 的本征值范围为 `[0.398724,0.718127]`。这表明该候选的系数没有在已测阶数上爆炸，且矩阵-free action 数呈线性；dense multi-RHS 小格点时间不代表 GPU/stencil 性能。

![D11 Clenshaw error and action-count diagnostic](local_learned_smear_clenshaw_cpu_20261203_v1/clenshaw_error_cost.png)

新增 [`../../tests/test_optimize_local_learned_smear_clenshaw.py`](../../tests/test_optimize_local_learned_smear_clenshaw.py) 定向 **14 passed**；覆盖精确有理多项式变换、端点/控制点下界、对角谱 action、固定 toy 上的 contraction/error、线性调用数及报告 hashes。`py_compile` 与 `git diff --check` 通过；代码+报告改动后全仓 `python -m pytest -q tests --tb=short` **1009 passed in 178.70 s**。方法分母为 `7/7/0/0`（七个多项式阶数），物理证据仍 `1/0/0/1`；没有训练 `D_i`、held-out objective 或 same-budget SLSQP/degree-4 Chebyshev 风险对照。

**关闭范围与未决门。**本轮关闭的是“O(d) Clenshaw 是否可在精确多项式层面表示同一 Bernstein 根近似并降低 Y action 数”的 CPU 机制问题；未证明 binary64 recurrence 对所有输入保持 under-approx、正性、收缩或指定误差。D11 仍需可复核的 outward arithmetic receipt（或经审阅的精确/补偿执行）、获准 RunSpec-bound SU(3) links 与 canonical kernel review、held-out 学习效果和生产成本。D06 仍需独立 D04 reference、同 macroblocks/目标/precision 的 trainable-W / 同预算 SLSQP / degree-4 Chebyshev 三臂配对 bounded-risk 与全成本收据，以及 Markov/TV 校准和独立审阅。缺这些证据前继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；两个 Optimize 对照和 `r_star=10/9` 不变。

### 2026-12-03 D11 局域 learned smear 与全局 SLSQP / 固定 degree-4 对照：合成 operator-mimic

按“学习型 smear 是否可能胜过 SLSQP”的 CPU 可执行边界，新增 [`local_learned_smear_training_diagnostic.py`](local_learned_smear_training_diagnostic.py)、[`../../tests/test_optimize_local_learned_smear_training.py`](../../tests/test_optimize_local_learned_smear_training.py) 和报告 [`local_learned_smear_same_budget_cpu_20261203_v2/`](local_learned_smear_same_budget_cpu_20261203_v2/)。固定教师是局域 plaquette-trace sigmoid controls（4 个可学习 `D_i`、`D4=I`）；在合成 `2^3` SU(3) links 上构造 dense `P_U`，local arm 拟合 8 个参数，global SLSQP 拟合 4 个单调 degree-4 Bernstein controls，二者均使用每臂最多 160 次 objective callback 的单起点合同；另外列出固定 degree-4 Chebyshev 控制。目标为教师与候选 `P_U` 之间归一化 Frobenius operator-mimic loss，不是 D04 risk 或 D06 bounded block-risk。

图见报告目录中的 `learned_vs_global_slsqp.png`：左图放大两个优化臂，右图用对数纵轴保留固定基线，避免约 0.063 的固定曲线压扁约 `5e-4` 到 `8e-4` 的优化臂差异。12 个训练配置和 64 个独立生成 held-out 配置均有效（配置分母 `76/76/0/0`）。local arm 用满 160 次后 `OBJECTIVE_CALL_BUDGET_EXHAUSTED`，所以按单次拟合结果分母计为 `1/0/1/0`；报告的 local 参数仅是失败拟合前 best evaluated point。global SLSQP 以 61 次回调收敛，结果分母 `1/1/0/0`。描述性 held-out loss 为 local best-so-far `0.0005100 ± 0.0003284`、global SLSQP `0.0007829 ± 0.0003676`、fixed degree-4 `0.0630508 ± 0.0054959`（`±` 是配置间 SD，不是置信区间）；训练均值依次为 `0.0004307 / 0.0006909 / 0.0627811`。local 的 held-out controls 在空间上有变化。数值展示出该局域函数类在这个预先固定的同族教师 toy 中可以给出更小的 best-so-far mismatch，但 local solver 未成功，因此**不能**据此说 learned smear 在同预算下胜过 SLSQP；若作为 D06 solver arm，失败仍依合同记入最大 bounded loss `1`，不能用 best-so-far 数值替代失败处理。这里的 operator-mimic 诊断不是 D06 数据，故没有套用其风险估计器。

定向测试 **3 passed**：校验 summary/图和 hash、显式失败拟合分母、实际 local control fields 与 `local_learned_smear.py` 一致，并通过改变 held-out 面板数量检查拟合参数/回调数不变（无 held-out 调参）。报告保留 protocol、源码及 artifact hashes、CSV 和文字流程；成本计时是小格点 NumPy 诊断，不外推 GPU。训练与 held-out 都来自同一人工 Haar-link 生成器，教师与候选同族，local 参数数是 global 的两倍；因此只说明条件表达能力，不说明教师的物理合理性、估计器覆盖、训练泛化到 ensemble，或超过 D06 三臂配对 bounded-risk。

文字流程：`预先固定的局域教师 -> 独立生成 train / held-out SU(3) panels -> 同一 dense P_U mimic loss -> local 8 参数 SLSQP 与 global 4 控制 SLSQP（各自单起点、160 callback cap）+ fixed degree-4 control -> 保留失败/收敛状态与 held-out loss/cost -> 仅作函数类表达性诊断`。

**下一步：**先在同一 160 objective/gradient 总调用合同下改进局域模型的单起点收敛（参数尺度、稳定特征标准化、受约束参数化和可审解析/自动微分梯度；每次有限差分 probe 均计一次调用），同时补充实际收敛残差/KKT 和 solver-native `nfev/njev` 对账。每一轮必须给 local / global SLSQP / fixed degree-4 Chebyshev 三臂图、held-out 配置分布、完整训练/solve/inference/setup 成本和 `planned/valid/failed/abstained`，不得删掉失败臂。不要只换 seed 扩 synthetic panel；下一次有信息量的执行应等冻结的 D04 reference objective / RunSpec 与相同 paired macroblocks，之后才用 source-bound SU(3) data 训练并评估 `D_i`。同时继续要求 D11 outward arithmetic / `epsilon_num`、canonical operator review 和真实生产成本 receipt；D04/D06/D11 生产门仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-03 同预算 local learned-smear 解析梯度复核（synthetic only）

按上项先修单起点数值条件，没有扩 seed/panel，也没有改 D04 objective。训练集的局域 plaquette feature 只用训练行计算均值/标准差，held-out 行沿用该变换，避免 validation 泄漏。对 $P_U=\sum_{i=0}^3R_iD_iR_i+R_4D_4R_4$、$D_i=\operatorname{diag}(\sigma(a_i+b_i z))$，解析梯度用
$$
\partial_{a_i}P_U=R_i\operatorname{diag}(\sigma_i(1-\sigma_i))R_i,\qquad
\partial_{b_i}P_U=R_i\operatorname{diag}(\sigma_i(1-\sigma_i)z)R_i,
$$
再对归一化 Frobenius loss $\|P_U-P_{teacher}\|_F^2/\|P_{teacher}\|_F^2$ 用 $2\operatorname{Re}\langle P_U-P_{teacher},\partial P_U\rangle/\|P_{teacher}\|_F^2$。新增 central finite-difference 对账与单调控制 PAVA 投影测试；**5 个定向测试通过**。Local 的 160 预算按 objective callback + analytic-gradient callback 计数；global SLSQP 的 finite-difference probes 均通过 `nfev` 进入同一预算，不将 `njev` 重复加算。若 cap 中断，OptimizeResult 原生计数不存在时输出 `null`，但 wrapper 已发生调用仍留在分母。

图文报告 [`local_learned_smear_same_budget_cpu_20261203_v3/README.md`](local_learned_smear_same_budget_cpu_20261203_v3/README.md) 与 [`learned_vs_global_slsqp.png`](local_learned_smear_same_budget_cpu_20261203_v3/learned_vs_global_slsqp.png) 保留 local / same-budget global SLSQP / fixed degree-4 Chebyshev 三臂、每配置 held-out box plot、完整成本分层与分母。图左是两优化臂训练/held-out mean 及 solver 残差；中图把固定强基线放在 log scale；右图是 64 个 held-out 配置的 loss 分布。Local `66 nfev + 66 njev = 132/160`，native counters 对账成功，盒约束 projected-gradient residual `6.92e-7`；global finite-difference `61/160` objective probes，native `nfev/njev=61/12`，单调多面体 projected residual `2.04e-6`。两臂均 SLSQP_SUCCESS、solver denominator 各 `1/1/0/0`。held-out operator-mimic mean 分别为 local `2.96e-11`、global `7.83e-4`、fixed degree-4 `6.31e-2`；该巨大差异符合**局域教师和候选同族**这个预先固定的表达能力负载，不能外推为格点物理收益，且 local 有 8 个参数、global 有 4 个。

报告 hash 检查 source `7/7`、artifacts `6/6` 通过。该机制试验关闭“local toy optimizer 是否可在受限 call budget 下收敛、解析梯度是否与 finite difference 一致”的 CPU 边界；不关闭 D11 的 outward arithmetic、`epsilon_num`、canonical kernel review、真实设备 cost，也不回答真实 D04 风险。下一步停止增加同族模拟面板；要判断学习型 smear 是否能改善物理任务，必须接获准且 source-bound 的 SU(3) 输入、冻结 D04 objective/RunSpec 和 paired macroblocks，给 D06 trainable-W / 同预算 SLSQP / degree-4 Chebyshev bounded-risk 三臂及全成本/失败分母，另做独立 held-out coverage。所有生产门继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-03 D11 Clenshaw 后验残差和：精确有理数定理夹具

新增 [local_learned_smear_clenshaw_residual.py](local_learned_smear_clenshaw_residual.py) 的 clenshaw_residual_error_bound、runner [local_learned_smear_clenshaw_residual_diagnostic.py](local_learned_smear_clenshaw_residual_diagnostic.py)、回归 [../../tests/test_optimize_local_learned_smear_clenshaw_residual.py](../../tests/test_optimize_local_learned_smear_clenshaw_residual.py) 和图文报告 [local_learned_smear_clenshaw_residual_20261203_v1/](local_learned_smear_clenshaw_residual_20261203_v1/)。推进范围是“如何把生产端未来给出的逐 stage outward residual receipt 组合成 Clenshaw 输出误差”，不是生成 GPU residual receipt。

对精确多项式 p(Z)=Σ(k=0..d)c_k T_k(Z)，Clenshaw 递推 b_k=2Zb_(k+1)-b_(k+2)+c_kv；设实际递推满足 bhat_k=2Zbhat_(k+1)-bhat_(k+2)+c_kv+r_k，最终线性组合另有 residual r_out。定义 e_k=bhat_k-b_k 后，解二阶递推并用恒等式 ZU_(j-1)(Z)-U_(j-2)(Z)=T_j(Z)，得到

p_hat(Z)v-p(Z)v = Σ(k=1..d) T_k(Z) r_k + r_out。

若 Z=Z† 且 ||Z||₂≤1，则谱定理给出 ||T_k(Z)||₂≤1，故后验输出误差满足 ||error||₂≤Σ||r_k||₂+||r_out||₂。该界不随 Clenshaw 中间 b_k 的大小按 Fibonacci 上界膨胀；但误差项必须包含每次 apply-Z、向量加法、标量系数舍入、输入向量误差，以及最终线性组合的全部误差。helper 只接收 exact integer/Fraction 形式的非负 residual norm 上界，并以 Fraction 精确求和；缺一个 stage 就拒绝不完整 ledger。

图示的 degree-5 rational fixture 取 Z=[[1/3,1/6],[1/6,1/3]]，本征值 {1/2,1/6}。直接 Chebyshev 作用、扰动后的 Clenshaw recurrence、每 stage residual 转移恒等式均以 Fraction 精确核对。注入的 residual 向量确切传到输出；观测 2-norm 为 0.0003256408，Σ L1 residual 上界为 0.00137221，上界/观测比约 4.21。缺失一个 recurrence-stage residual 的负控弃权。场景分母 3/2/0/1；物理证据分母 1/0/0/1。

图左列各 stage 的 residual 上界；中图比较精确输出误差和其总上界；右图标出 Hermitian contraction 前提、residual 必须覆盖的项以及生产缺口。定向测试 7 passed；py_compile、git diff --check 通过；source hashes 3/3，artifact hashes 5/5。

![D11 Clenshaw stage residual 和输出误差包络](local_learned_smear_clenshaw_residual_20261203_v1/clenshaw_residual_envelope.png)

**后续执行要求：**把 reader 定义为每个 k 的 outward 2-norm residual、final-output residual、exact coefficient/input binding、operator hash 与 ||Z||₂≤1 证明；生产运行时任何未记录 stage、非 Hermitian/operator 范数未证、overflow 或 residual cap 超额均 ABSTAIN。随后在 canonical matrix-free Y kernel 上逐项导出 residual，向上传播到五个 sqrt(B_i) actions、D_i sandwich、Gaussian outer sandwich 与既有 epsilon_num；需要 source-bound links 和 kernel review，GPU 上的 bound 必须向外舍入。当前 fixture 的向量维度为 2、矩阵有理且 residual 为人工注入，没有证明 binary64、complex128、GPU fused operation 或真实 D11 对象。故 D11/D06 仍 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed；D06 trainable-W / 同预算 SLSQP / degree-4 Chebyshev bounded-risk 比较未改变。

### 2026-12-03 D11 奇数 Bernstein 根共享因子与局部调用量

新增 `local_learned_smear_odd_factorization.py` 的 matrix-free 候选、`local_learned_smear_odd_factorization_diagnostic.py`、定向测试与 `local_learned_smear_odd_factorization_20261203_v1/` 图文报告。此边界只缩减 degree-4 local learned-smear 的算子应用数量，不改变 D11 controls、D04 objective 或 Optimize 主比较臂。

记 `U=4Y(I-Y)`。五个 Bernstein 根可写成 `R0=(I-Y)^2`、`R1=(I-Y)sqrt(U)`、`R2=sqrt(6)Y(I-Y)`、`R3=Y sqrt(U)`、`R4=Y^2`。即使局部对角 `D1,D3` 不与 `Y` 对易，也可不移动 controls 而合并
`R1 D1 R1 + R3 D3 R3 = sqrt(U) K sqrt(U)`，`K=(I-Y)D1(I-Y)+Y D3Y`。在 `0<=Y<=I`、`0<=D_i<=I` 下，`0<=K<=(I-Y)^2+Y^2<=I`。精确 Bernstein 下界多项式 `p_d` 满足 `0<=p_d(U)<=sqrt(U)`，故替换共享的两次根作用后仍有正性，并且 odd contribution 不超过原 odd Bernstein 项；精确多项式误差为 `2 epsilon`。纳入现有 Chebyshev 系数转 float 的保守界为 `2 epsilon+epsilon^2`，Clenshaw/Y 的运行时舍入尚未计入。

现有五个根各用两次 `d` 阶、每阶 4 次 `Y` 的 Clenshaw，共 `40d` 次 `Y`/smear-vector；合并后两次 `p_d(U)` 每次每阶 2 次 `Y`，另有显式 `R0/R2/R4` 的 12 次及 `K` 的 4 次，总计 `4d+16`。`d=64` 从 `2,560` 降至 `272` 次，Gaussian `G^2` 外夹层两边各两次 `Y` 后为 `2,564` 对 `276`。在固定 seed 的 dense `8x8` synthetic contraction 上，`d=64` 两方案对精确 dense root 的谱范数误差分别为 `.0162552` 与 `.00207141`；结构计数不是 wall-time 结果，也不代表物理风险改善。

![D11 奇数根共享因子误差与 Y 调用量](local_learned_smear_odd_factorization_20261203_v1/factorized_error_cost.png)

文字流：`R1/R3 共用 U -> 不交换局部 D_i、只在两端因子化 -> p_d(U) K p_d(U) -> 误差与 Y-call 对照 -> runtime residual/GPU timing/D04 paired risk 仍独立开放`。本轮 synthetic degree rows `4/4/0/0`；物理 D11 runs `1/0/0/1`。不将 exact-arithmetic positivity 当成 binary64 runtime certificate。

**generic callback 的 CPU 数值边界见下节；canonical/source-bound kernel、runtime residual 与设备计时仍未闭合。**下一步将 Clenshaw stage residual ledger 为 `U=4Y(I-Y)` 的组合 action 向外传播 `epsilon_num`，核查 `K` 构造、`sqrt(6)`、算符 hash 与 source layout；只有仓库出现/获准真实 canonical kernel 后才接其 CPU path。随后做一次设备计时/调用审计，不再扩充同族模拟面板。GPU stencil、内存、setup/solve/inference 总成本和 outward residual 均须独立记录。物理效能仍须在冻结 D04 RunSpec 与 paired macroblocks 上比较 local learned-W、同预算 SLSQP 和 fixed degree-4 Chebyshev 三臂及 bounded block-risk/失败分母。所有物理门继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 odd-factorization 的谱边界、端点与多 RHS CPU 检查

新增 [`local_learned_smear_odd_boundary_diagnostic.py`](local_learned_smear_odd_boundary_diagnostic.py)、[`../../tests/test_optimize_local_learned_smear_odd_boundary.py`](../../tests/test_optimize_local_learned_smear_odd_boundary.py) 与图文目录 [`local_learned_smear_odd_boundary_cpu_20261203_v1/`](local_learned_smear_odd_boundary_cpu_20261203_v1/)。用 seed `20261203` 构造 unitary-conjugated `Y`，谱为 `[0,1e-8,0.17,0.73,1-1e-8,1]`，site-diagonal `D_i` 因而与非对角 `Y` 不对易，且 `D4=I`。`degree=32` 时 shared-root factorized action 对 dense exact-root target 的谱范数误差为 `0.00153896`，未共享五根的 Clenshaw baseline 为 `0.0308053`；当前系数转换多项式的统一误差界为 `0.265625`，很宽但观测误差在界内。输出特征值为 `[0.207420,0.9999999999999994]`。三 RHS 批量 action 与逐列 action 的 Frobenius 差为 `8.57e-16`。

解析端点测试给出 `Y=0 -> P=D0` 和 `Y=I,D4=I -> P=I`，观测误差都为零。degree 32 每 RHS 的结构成本为 shared-root `144` 次 `Y`、未共享 baseline `1280` 次；三列一起传给 callback 时记录 144 个批量 `apply_y` 调用，按列折算为 432 个 vector actions。图文和 source/artifact hashes 在目录中；定向测试 **3 passed**，覆盖谱边界、多 RHS 一致性、非对易控制和两端点。

![D11 odd-factorization 谱边界误差与调用量](local_learned_smear_odd_boundary_cpu_20261203_v1/spectral_boundary_and_cost.png)

该检查只用 dense 矩阵乘法充当通用 `apply_y` callback，**不是 canonical lattice `Y` stencil 的实现/验证**。误差界没有纳入 binary64 Clenshaw、`U=4Y(I-Y)` 两次 `Y` 应用、局域 `K` sandwich 或 Gaussian 外夹层的运行时 residual；没有 SU(3) source bytes、算符/布局 hash、GPU timing 或 `epsilon_num` receipt。保持 D11/Optimize `NOT_READY/UNCERTIFIED`，并按上段要求继续闭合 stage residual 的 outward 传播与 kernel review。


### 2026-12-03 D11 odd-factorized Clenshaw 中 Y→U→Z 残差的有理组合边界

为延伸上一节“GPU/source-bound residual 尚未具备”的 CPU 方法边界，新增 [`local_learned_smear_odd_residual.py`](local_learned_smear_odd_residual.py)、runner [`local_learned_smear_odd_residual_diagnostic.py`](local_learned_smear_odd_residual_diagnostic.py)、测试 [`../../tests/test_optimize_local_learned_smear_odd_residual.py`](../../tests/test_optimize_local_learned_smear_odd_residual.py) 和图文报告 [`local_learned_smear_odd_residual_20261203_v1/`](local_learned_smear_odd_residual_20261203_v1/)。前提 receipt 绑定的 Hermitian 算符满足 `0<=Y<=I`，所以 `U=4Y(I-Y)`、`Z=2U-I` 是收缩算符。对每个实际 stage 的两次顺序 Y action 误差 `e1,e2` 以及 U/Z 组合算术余项 `eU,eZ`，由 `Y_hat x=Yx+r1`、`Y_hat(Y_hat x)=Y²x+Y r1+r2` 且 `||Y||<=1` 得 `||Z_hat x-Zx|| <= 16 e1+8 e2+2 eU+eZ`。Clenshaw 中间 stage 的该项再乘 2，并加 separately recorded 的 doubling、subtract、coefficient-product 和 add residual；最终 polynomial combination 只乘一次。输入向量自身误差再用精确系数 L1 上界 `sum |c_k|` 单独计入。helper 对所有传入非负整数/Fraction 余项做 exact rational 组合，检查每个 `k=d,...,1` 的 stage 完整、算符/系数/输入和谱证明 SHA-256 格式，以及谱区间在 `[0,1]` 内。

图示为 synthetic `Y=diag(1/4,1/2)`、degree 5、手工给定有理数 residual ledger。总组合上界 `1211871/128000000 = 0.009467742...`；缺失一个 recurrence stage 和把谱区间扩到负值的负控都明确弃权。场景分母 `3/1/0/2`，物理 residual receipt `1/0/0/1`；定向测试 **7 passed**，source/artifact hashes 在报告复核。

![odd-factorization Y→U→Z→Clenshaw 残差组合图](local_learned_smear_odd_residual_20261203_v1/odd_factorization_residual_composition.png)

该 helper 只是在给定每个 residual、输入误差和 spectrum receipt 后组合算术上界；hash 字段不验证 receipt 的事实内容。本诊断是人工 residual 合成例，未运行 canonical Y stencil/GPU，未涵盖每个 stage vector 自身的独立 source hash，也未传播 `K` 的构造、局部 `D_i` 夹积、`sqrt(6)`、`G²` sandwich、布局/reduction 与最终 whole-smear error。下一执行者若仍无获准生产 kernel，应在 CPU reference 上补齐这些复合算子项和逐 stage vector identity；只有实际 exporter 给出 outward residual 算法、SU(3)/layout/operator bytes 与独立 norm/spectrum proof 后，才能把状态写成 runtime conditional receipt。D11、D06 生产门继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 理论复核补充：D04 非线性拟合的卡方自由度与 D11 sandwich 误差

**D04:** 在固定真模型、已知高斯协方差且 whitening support rank 为 $r$ 时，固定真参数处的 $Q(\theta_*)$ 服从 $\chi^2_r$。对任何拟合器，$Q_{\min}\le Q(\theta_*)$，所以用完整 support-rank 临界值构造保守拒绝规则是可行的：只有带证明的全局下界 $Q_{\min}^{LB}>q_{1-\alpha}(\chi^2_r)$ 才拒绝。非线性、边界/有序质量参数拟合后的 $Q_{\min}$ 一般不精确服从 $\chi^2_{r-p}$；不能把“观测数减拟合参数数”的自由度当作 exact GOF。当前 `d04_raw_reference.py` 的 `gof_p_approx` 明确是 approximate GLS diagnostic；若协方差由同一面板估计/收缩、模型被筛选、数据有依赖或存在谱失配，必须校准完整拟合流程并保留失败分母。该说明不改变现有代码输出，但确认 approximate p 不可填生产门。

**D11:** 对 $P=\sum_i S_iD_iS_i$，若外部证明 $S_i=S_i^\dagger$、$\|S_i\|\le1$、$0\preceq D_i\preceq I$，且每个实现 $\widehat S_i$ 的**统一算符范数**误差 $\|\widehat S_i-S_i\|\le\epsilon_i$ 已向外认证，则

```text
||S_hat_i D_i S_hat_i - S_i D_i S_i|| <= 2 epsilon_i + epsilon_i^2
||P_hat - P|| <= sum_i (2 epsilon_i + epsilon_i^2).
```

这可作为继续传播到 $K$、`sqrt(6)` 项及 Gaussian $G^2$ sandwich 的误差账入口；人工注入的单向量 residual 或 hash 字段不等于此 uniform operator bound。还需按实际 factorization 把每级算符应用、局域控制、系数转换、reduction 和外夹层逐项纳入，并交 source-bound outward receipt。D06 的固定效应门和两条 comparator 不因这一算符误差式而改变；同一数据/RunSpec 的 learned-W、同预算 SLSQP 与 degree-4 Chebyshev paired risk/cost 仍未获得生产输入。

### 2026-12-03 D11 从 Clenshaw 残差到完整 Gaussian sandwich 的条件误差预算

新增 [`local_learned_smear_full_operator_error_budget.py`](local_learned_smear_full_operator_error_budget.py)、runner [`local_learned_smear_full_operator_error_budget_diagnostic.py`](local_learned_smear_full_operator_error_budget_diagnostic.py)、测试 [`../../tests/test_optimize_local_learned_smear_full_operator_error_budget.py`](../../tests/test_optimize_local_learned_smear_full_operator_error_budget.py) 和[图文报告](local_learned_smear_full_operator_error_budget_20261203_v3/README.md)。这项 CPU 延伸补齐了前述理论入口中缺失的链路：`Y→U=4Y(I-Y)→Z=2U-I→Clenshaw root→S K S + R0/R2/R4 terms→P accumulation→G² P G²`。所有误差输入使用 exact `Fraction` 累积；`G` 的 norm cap 固定用现有合同 `8/5`。

关键修正是误差类型必须匹配下游用途。上一版 odd-Clenshaw fixture 的值是指定输入向量的 2-norm residual，不能升级为 `||S_hat-S||_2`。新 reader 明确要求每项为 uniform operator-norm bound；单向量 scope 负控返回 `ABSTAIN`。共享根误差分为精确 Bernstein lower polynomial 的 scalar 逼近误差 `eQ`，以及 binary64 系数转换和 Clenshaw runtime ledger 的实现扰动 `eI`。因为 exact Bernstein lower polynomial 自身是 contraction，odd sandwich 用

```text
e(K) <= 4 eY + 2 eY^2 + (d1+d3)(1+eY) + eK_arithmetic
e(S K S) <= eI(1+eK)(2+eI) + eK + 2 eQ + eodd_arithmetic
eP = direct(R0,R2,R4) error sum + e(SKS) + eP_accumulation
e(H P H) <= eH(1+eP)(g^2+eH) + g^2 eP(g^2+eH) + g^2 eH + eouter_arithmetic
eH <= eG(2g+eG) + eG2_arithmetic,  g <= 8/5
```

这里需要独立 receipt 证明 exact degree-4 Bernstein partition、控制处于 `[0,1]`、`D4=I`，从而 `||P||<=1`；函数只按此条件组合误差，不会由 hash 格式或 scope 字段证明实际来源正确。

图的左侧显示 degree `4,8,16,32,64,128` 下的 Bernstein 根逼近、系数转换、人工 uniform Clenshaw residual 和完整 sandwich 上界；右侧把 degree 128 的嵌套上界路径拆成 direct terms、odd term、`P`、左右 `G²` 与外层 arithmetic。该人工 ledger 下，`eS/eP/final` 分别为：degree 64 `0.0883883 / 0.176777 / 1.15852`；degree 128 `0.0625 / 0.125 / 0.8192`。按运行结构调用数 `4d+16`，相应的 degree 128 根算子成本为每 vector 528 次 `Y` action；因此 `.8192` 既非小的 `epsilon_num`，也不是物理门槛，只显示通用最坏情况 envelope 仍偏宽、逼近误差占主导。degree 扫描分母 `7/6/0/1`（6 个 synthetic degree case 有效、单向量负控弃权）；物理收据 `1/0/0/1`。定向测试 **9 passed**，exact rational grid 检查 Bernstein 根包络，报告/source hashes 全部匹配。`physical_score=null`。

v3 新增 `propagate_fixed_neumann_factorized_d11_operator_error`，将 fixed-Neumann `m−1` 个 recurrence-stage 与最终输出的 uniform residual，先按精确恒等式 `r_out + U Σ_j E^(m−1−j) r_j` 组合成根算子实现误差，再与全谱解析逼近界一起输入同一个 `P/G²PG²` reducer。适配器要求 incoming `input_error=0`，因为非零单向量误差不是诱导算子范数；上游 `Y/G` 输入误差必须留在外层对应账目。合成 `m=4` 例的 root approximation / implementation / combined error 分别为 `0.1583881481 / 8.75e−15 / 0.1583881481`，全链上界约 `2.07603`，结构成本 `P=32`、`G²PG²=36` 次 `Y` action。左图在同一 root-action 预算处标出 fixed-Neumann 根与全链界；v3 method 分母 `8/7/0/1`，物理收据仍 `1/0/0/1`。这些 residual 是人工 `δI`，只核对代码接线与精确有理数传播，不是实测 runtime residual。新增连接器负控后定向测试为 **11 passed**；本轮全量 `python -m pytest -q tests/test_optimize*.py --tb=short` 为 **470 passed in 213.91 s**。v3 的 7 个 source 与 4 个 artifact hashes 匹配。本机环境核查为 macOS 26.6.2 arm64，`nvidia-smi`、`nvcc`、`mpirun`、`mpiexec` 均不存在，故本轮没有 GPU/MPI 运行条件；这属于未运行的环境边界，不是算法失败。

文字流程：`source-bound spectrum/factorization preconditions -> exact Bernstein approximation + coefficient conversion + uniform stage residual -> eS -> direct/odd sandwich and K -> P -> two G² applications -> total operator error bound`。本诊断的 uniform residual 是人为设定的 `$\delta I$` 上界，只在该 synthetic fixture 中确为算符范数；没有实际 canonical stencil、SU(3) bytes、binary64 outward receipt、GPU/MPI、独立 reviewer 或用户确认的 `epsilon_num` threshold，也没有读取任何训练/验证/sealed data。

**下一位执行者：**scalar-root 解析比较、非对易 `D_i` 固定夹具与 fixed-Neumann→full-smear reducer 接线现已完成；下一步应构造真实可复算的 outward per-stage **uniform operator-norm** residual exporter，先从公开 identity-link CPU `Y` stencil 开始，不把人工 `δI` ledger升级成 measured receipt。Exporter 要逐项覆盖 `Y→U→E`、复递推/输出、局部 `K`、`R0/R2/R4`、`P` accumulation、每次 `G`、reduction、overflow 与实际 fused-operation 路径；每条记录绑定同一算符、布局、系数和源 hash，非零 incoming-vector误差归到外层而不得冒充根算子误差。将账本送进新 adapter 与 Bernstein reducer 后，用 exact Fraction reference 做边界/负控，并比较同样 `Y`-action 数和总 walltime。生产 SU(3) exporter / GPU smoke 只在对应 source bytes 获准且存在可审阅 arithmetic 依据时再做；不在当前 TODO 中读取 sealed 输入。该预算仍不替代 D04 reference、D06 paired macroblock risk/cost、独立 review 与用户冻结的数值阈值；Optimize 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 正有理 `sqrt(U)` 候选的端点与误差界

新增 [`local_learned_smear_rational_sqrt.py`](local_learned_smear_rational_sqrt.py)、诊断 runner [`local_learned_smear_rational_sqrt_diagnostic.py`](local_learned_smear_rational_sqrt_diagnostic.py)、测试 [`../../tests/test_optimize_local_learned_smear_rational_sqrt.py`](../../tests/test_optimize_local_learned_smear_rational_sqrt.py) 与[最新图文报告](local_learned_smear_rational_sqrt_20261203_v3/README.md)（v2 的较松 Neumann-tail 诊断保留作历史快照）。精确有理候选为 `q(x)=2x/(1+x)`，对应 `Q(U)=2U(I+U)^(-1)=2[I-(I+U)^(-1)]`。令 `t=sqrt(x)∈[0,1]`，则

```text
sqrt(x)-q(x) = t(1-t)^2/(1+t^2) >= 0
sup error <= max_{t∈[0,1]} t(1-t)^2 = 4/27, attained by this looser bound at t=1/3
q(0)=0; q(1)=1; 0<=q(x)<=sqrt(x)<=1
```

因此只要 `U` Hermitian 且谱在 `[0,1]`，函数演算给出 `0<=Q(U)<=sqrt(U)<=I`。在共享 odd term `S K S` 中，精确候选替换的算符误差不超过 `8/27`；再乘合同 `||G||<=8/5` 得到条件性理想外夹层上界 `(8/5)^4×(8/27)=1.941807...`。该界不含 inverse-solve/舍入残差。精确 rational 数值实现仍需给所有单位 RHS 的逆作用误差界，单次 adaptive-CG residual 不够。

新增固定次数的 Neumann 多项式版本，避免将 RHS-dependent adaptive solve 错当固定线性算符。令 `A=I+U`、`E=I-A/2=(I-U)/2`，则 `0<=E<=I/2`，并定义 `Q_m(U)=U∑_{j=0}^{m-1}E^j=Q(U)(I-E^m)`。因此 `Q_m` 对 RHS 线性，`0<=Q_m<=Q<=sqrt(U)<=I`，且精确保持 `Q_m(0)=0,Q_m(1)=I`。比通用 `||Q-Q_m||<=2^-m` 更紧的尾项界来自 `q(x)E(x)^m<=2^(1-m)x(1-x)^m`，右侧在 `x=1/(m+1)` 取最大；故 `||sqrt(U)-Q_m||<=4/27+2^(1-m)m^m/(m+1)^(m+1)`。该全域界不靠网格外推，但浮点实现误差仍需独立 outward receipt。按既有 action 约定，degree `m` 两次 root 应用的总账为 `16+4m` 次 `Y` action，与 degree-`m` Bernstein 相同。

图左同时画出 `sqrt(x)`、精确 rational 下界和 `m=4` 固定多项式；图右按相同结构 `Y`-action 数比较 Bernstein 保守界、固定多项式解析界及 9×9 人工 fixture 的 all-RHS 实测矩阵 2-范数。等 action 下，degree 4/8/16 时固定多项式界分别为 `0.15839/0.14849/0.14815`，Bernstein 界为 `0.35355/0.25000/0.17678`；degree 32/64/128 时 Bernstein 的 `0.12500/0.08839/0.06250` 更紧于固定多项式渐近 `4/27≈0.14815`。这比较的是理论 root-error 上界及结构 action 数，不是 walltime 或物理结果。9×9 fixture 的 m=4/8/16/32/64/128 all-RHS 根算符误差约为 `0.14194/0.13488/0.13457/0.13457/0.13457/0.13457`，均低于新解析界；浮点最小特征值在 `-4.6e-16` 至 `0` 附近，反映舍入量级而非正性 outward 证明。精确有理 scalar grid `103/101/0/2`，固定多项式精确有理网格 `606/606/0/0`，矩阵 fixture `6/6/0/0`，生产收据 `1/0/0/1`。定向测试 **10 passed**，Optimize 全量 CPU 回归 `tests/test_optimize*.py` **454 passed in 127.94 s**；`py_compile` 与 v3 report source/artifact SHA-256 通过。`physical_score=null`。

文字流程：`source/spectrum receipt: U∈[0,1] -> exact rational Q(U) -> fixed Q_m=Q(I-E^m) -> uniform root error 4/27+2^-m -> odd sandwich -> full G²PG² -> add outward binary64/action receipts`。固定多项式的 all-RHS exact-arithmetic bound 已从谱演算得到；adaptive CG 单 RHS residual 仍不能当诱导算符范数。

同一 canonical matrix-free `Y` 的 CPU root-only 实测已于下一节完成；剩余工作转为非恒定局部 `D_i` 的 odd sandwich 与完整 `G²PG²`，再补 uniform runtime-error receipt。不得因此替换用户冻结的 degree-4 strong baseline、SLSQP 对照或 `r_star=10/9`；D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 同一 canonical Y 上固定 Neumann 与 degree-4 Bernstein 根对照

新增 [`local_learned_smear_fixed_neumann.py`](local_learned_smear_fixed_neumann.py) 的 fixed-action root runner、[`local_learned_smear_same_y_diagnostic.py`](local_learned_smear_same_y_diagnostic.py)、定向测试 [`../../tests/test_optimize_local_learned_smear_fixed_neumann.py`](../../tests/test_optimize_local_learned_smear_fixed_neumann.py) 与[图文报告](local_learned_smear_same_y_20261203_v6/README.md)。实现通过与 `apply_sqrt_u_bernstein_clenshaw` 相同的 callback，应用 `Q₄(U)=UΣ_{j=0}³[(I−U)/2]^j`；两种根在每 RHS 下都严格计数 8 次 `Y` action。实验使用已有 `kernels.apply_kernel` 周期三维 stencil、恒等 SU(3) links、单位方向权重和同一批 2 个 `complex128` RHS；通过 FFT 自由场符号检查 field layout、Y action 与 periodic shifts。

连续谱上的 root gap 用 exact `Fraction` 证明，而不是将稠密浮点扫描当成定理。两条 degree-4 多项式均有 `[0,1]` 内单调 Bernstein controls；由控制点差分得精确 `||p′||≤2`、`||p″||<6`，故 `F(t)=t−p(t²)` 满足 `|F″|≤28`。对 `t=i/1000` 逐点 exact rational 求最大值，再用 chord interpolation remainder `28/(8×1000²)` 外夹全域最大 gap。报告得到 Bernstein `0.1336583219 ≤ sup gap ≤ 0.1336605793`、Neumann `0.1419845895 ≤ sup gap ≤ 0.1419864333`，两个区间严格分离；控制点、Fraction 端点及转换系数均写入 `summary.json`。有限 `12³` Fourier 谱的最大 gap 约为 Bernstein `0.133620`、Neumann `0.141850`，其中近最坏模式 `u≈0.08732`。因此在 degree-4、相同 8 次 Y-action 预算下，固定 Neumann 的 root approximation **没有胜过** Bernstein；之前比较 `0.15839` 与 `0.35355` 是比较松紧不同的上界，不能据此排序真实误差。

CPU 计时每臂 2 次预热、7 次重复；v5 中同批 2 RHS 单根中位数约 Neumann `5.77 ms`、Bernstein `5.76 ms`，多次运行的绝对时间随本机负载变化，不能宣称性能胜负。两臂对 FFT scalar-polynomial reference 的单批相对残差约 `5.0×10⁻¹⁶` 与 `4.3×10⁻¹⁶`。定向 tests **14 passed**，`py_compile` 通过，summary/artifact SHA-256 绑定 runner、kernel、root methods、test 与图文文件；图中同时显示两条 gap 曲线、严格连续上界和 `12³` Fourier 最大 gap。planned/valid/failed/abstained=`2/2/0/0`。

**理论/实现边界修正：**`4/27` 是 `q(x)=2x/(1+x)` 的方便上界，不是该 rational root 的精确最大 gap，也不是 fixed Neumann 误差的精确渐近 floor。控制点误差证明 `0≤p(U)≤sqrt(U)`，但对不与 `Y` 对易的 `D_i`，不能从 `p(U)≤sqrt(U)` 推出 `p(U)Kp(U)≤sqrt(U)Ksqrt(U)` 的 Loewner 序；应分别证明 `A D_i A≤A²`、`ΣR_i²=I` 以给出 positivity/contraction，再用 `||pKp−SKS||≤2||p−S||` 传播 norm error。近酉链接的 residual 也不自动给 `U≥0`：若仅知 `||L†L−I||₂≤ε`，可得扩展谱 `spec(U)⊂[-ε,1]`；root 的 PSD 逼近资格仍需 exact-unitary 结构或独立闭区间证明。160 次 objective/gradient evaluation 预算与 stencil Y-action 数是不同成本口径。

文字流程：`identity periodic links -> canonical K stencil -> Y Fourier symbol and exact [0,1] spectrum -> same batched RHS / 8 Y calls per root -> exact Fraction continuous gap envelope + finite-volume Fourier gap -> CPU walltime and FFT residual -> no full-smear or physical ranking`。本诊断没有非恒定 `D_i`、完整 `P`、Gaussian 外夹层、uniform binary64 operator receipt、GPU/MPI、trainable-W、SLSQP 或 bounded block-risk；identity links 仅是源布局与方法算子验证夹具，不代表生产 SU(3) ensemble。保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

新增 nested fixed-Neumann recurrence 的 exact residual identity reader `combine_fixed_neumann_uniform_residuals`。对 `s₀=v, sⱼ=v+E sⱼ₋₁`，stage residual 权重按 `||U|| ||E||^(m−1−j)` 精确以 `Fraction` 组合；reader 强制 `uniform_operator_norm` scope、完整 `m−1` residual denominator 和 `||U||≤1, ||E||≤1/2, ||Q_m||≤1`，拒绝 vector-only、float、缺项和越谱 cap。该 helper只组合调用方提供的上界，不产生运行时 residual 也不认证其来源。

### 2026-12-03 D11 非对易局部 controls 下的完整 fixed-Neumann/ Bernstein 对照

新增 [`local_learned_smear_same_y_full_diagnostic.py`](local_learned_smear_same_y_full_diagnostic.py) 与[图文报告](local_learned_smear_same_y_full_20261203_v7/README.md)。在 periodic `4³` 恒等 links 上，用 exact sparse `Fraction` 构造 canonical `Y` 和两个 exact root polynomial 的 `P`/`G²PG²` targets；用 seed `20261205` 生成 `{0,1/4,1/2,3/4,1}` 非恒定 dyadic local controls，`D4=I`，实测 `||[Y,D1]||₂=0.1961`。`Y` stencil 与 exact rational stencil 的 matrix 2-norm 残差为 0；解析周期 identity-link spectrum 为 `[0,1]`，数值 `eigh` 端点有 `O(10⁻¹⁶)` 误差。两方法沿完全相同的 matrix-free callback、field layout 与输入批次，`P=32 Y` actions、`G²PG²=36 Y` actions；这与 160 objective/gradient evaluation budget 是分开的成本维度。

单个固定控制 fixture 的 exact-polynomial approximation bias（相对 dense eigensolver ideal-root target）为：`P` Neumann `0.021818`、Bernstein `0.019984`；`G²PG²` 分别 `0.073432`、`0.067211`。matrix-free binary64 全基列 shadow 对 exact Fraction polynomial matrix 的 2-norm residual 为 `P: 3.70×10⁻¹⁶ / 2.63×10⁻¹⁶`、`G²PG²: 1.73×10⁻¹⁵ / 1.74×10⁻¹⁵`（Neumann/Bernstein 顺序）。这说明该 dyadic fixture 上 Bernstein root 的 polynomial bias 较小；它不是对所有 `D_i` 或物理 risk 的排序。时间每臂 2 warmups + 7 repeats，同批 2 RHS `G²PG²` median 约 `3.29 ms` / `3.49 ms`，不能用这点小体积 CPU 计时定性能结论。P 的 basis-shadow 对称部分本征值落在约 `[0.1644,1]`，数值检查与理论 contraction 相符。

图上左板拆出 exact polynomial bias，右板以 `log10` 显示 basis-shadow runtime residual；summary 分开保存 exact Fraction polynomial matrix、ideal-root reference、basis shadow、双 RHS residual、Hermiticity/eigenvalue 与 timing。完整 matrix-free basis columns只是线性化 shadow：实际浮点 primitives 对任意幅值 RHS 的统一误差仍未证明。图文流程：`exact identity-link Y -> nonconstant dyadic D_i / nonzero commutator -> exact Fraction P and G²PG² -> matrix-free binary64 basis shadow -> bias vs runtime residual -> stop before physical inference`。定向 tests **14 passed**，`py_compile` 通过，source/artifact SHA-256 在 v5 manifest 中绑定。`planned/valid/failed/abstained=2/2/0/0` 仅表示两种方法均完成该合成 fixture，不表示生产样本完成。

**下一位执行者（经后续 binary64 诊断修正）：**完整 binary64 输入域上的小型 scale-free uniform residual 与实际 binary64 输出不可兼得；具体反例及严格量化界见本文末尾。不要再把不加幅值域条件的 uniform residual exporter 当成必然闭合项。保留 uniform reader，但只在 receipt 显式声明并验证输入动态范围、绝对 underflow 项、无 overflow 和 outward rounding 时使用；另建独立的 `pointwise_named_rhs` ledger，将每个真实 stage 在同一已命名 RHS 上测得的 absolute residual 经理想算子范数上界传播。不得把 pointwise receipt 送入现有 `uniform_operator_norm` reducer。完成后扩展到 fixed-Neumann `Y→U→E` recurrence、root output、非恒定 `D_i` sandwich、`K`、`P` accumulation、每个 `G` 和最终范数归约；每项绑定 source/operator/layout/coefficient/input hash，并与 Bernstein Clenshaw 使用同一 RHS、精度、action/time 口径。负控覆盖缺 stage、scope 冒充、stage 错序、hash 失配、越谱、bad layout、overflow 与 Y-adjoint mismatch。当前只接通 identity-link CPU 的单个 Y action，不是全路径 outward receipt；GPU/MPI、production SU(3) data、trained-W、同预算 SLSQP 与 bounded block-risk gates仍开放，D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 full-smear 报告区分解析谱与数值 eigensolver 端点

复核 v5 报告时发现 `Y_spectrum_min_max` / `U_spectrum_min_max` 字段可能让读者把浮点 `eigh` 观测与严格谱证据混为一谈。full 报告 v7 [`local_learned_smear_same_y_full_20261203_v7/README.md`](local_learned_smear_same_y_full_20261203_v7/README.md) 将其拆开：identity-link 周期 Fourier 符号给 `spec(Y)=[0,1]`，因此解析上 `spec(U)=[0,1]`；同时独立记录 eigensolver 观测到的 binary64 `Y` 端点、未裁剪 `U` 极值，以及仅为计算 ideal-root 参考而裁剪到已知解析支持后的端点。报告明确裁剪只是实现参考算子的数值处理，不是额外的谱证书。v7 复跑后 polynomial bias、matrix-shadow 残差与 v5 相同到打印精度，计时仅属本机诊断；root v6/full v7 均通过 `py_compile` 与 artifact/source hash 复核；root v6 CSV 使用 LF 行终止符，避免被 Git 当作行尾空白。

![D11 full-smear 非对易 controls 误差分解图](local_learned_smear_same_y_full_20261203_v7/full_smear_error_decomposition.png)

文字流：`解析 Fourier 谱证明 [0,1] -> 记录 eigh 浮点端点 -> 记录 U 未裁剪极值 -> 仅按已知解析区间构造 root target -> exact polynomial bias 与 binary64 basis-shadow 分列`。这修正报告的证据标注，不增加生产证据，也不改变 fixed-Neumann 与 degree-4 Bernstein 在该 fixture 的比较。全局 floating-point operator receipt、GPU/MPI、真实 paired risk 与 D04/D06/D11 生产门仍未完成，状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-03 D11 binary64 次正规数域反例与 pointwise residual 传播

新增 [`local_learned_smear_subnormal_domain_diagnostic.py`](local_learned_smear_subnormal_domain_diagnostic.py)、点态组合器 [`local_learned_smear_pointwise_error_budget.py`](local_learned_smear_pointwise_error_budget.py)、两组定向测试及[图文报告 v11](local_learned_smear_subnormal_domain_20261203_v11/README.md)。诊断固定周期 `4³`、`NCOLOR=3`、恒等 SU(3) links、单位方向系数、`complex128`，用 flattened site-major/color 的单点实数 RHS，经仓库现有 `(K+5I)/12` CPU Y stencil；幅值扫描 `2^e, e=-1074,...,-1010`，逐点将实际输出与 exact `Fraction` 周期 stencil 比较。

解析量化界：最小次正规数 `η=2^-1074` 输入 `x=η e₀` 时，精确列只有 7 个非零输出：中心 `η/2`、六邻点各 `η/12`。float64 输出分量可取值只能落在以 `η` 为步长的格点上；中心至少误差 `η/2`，每个邻点至少误差 `η/12`，故**任何 binary64 输出**都满足 `||Yhat x−Yx||₂/||x||₂ ≥ sqrt((1/2)^2+6(1/12)^2)=sqrt(7/24)=0.5400617249`。这是该指定输入/输出格式的解析约束；不是整个输入域中对每个幅值都成立的水平误差下界。

当前 canonical CPU 实测最小次正规数输出 7 个分量均为零，点态残差比恰为 `sqrt(7/24)`、相对精确输出误差为 1；扫描跨入最小 normal 后快速降到舍入量级（`e=-1022` 时 `1.81×10^-16`，全扫描最小约 `1.13×10^-17`）。图左给残差/输入范数对幅值的变化，红色 X 只标 `e=-1074` 的量化点；图右逐分量画 exact `Yx/η` 与实际 float64 输出，避免将最小次正规数特例误读成全幅值下界。该结果说明：若 task 合同包含任意非零 binary64 RHS，则当前输出格式不可能满足“小型、与 `||x||` 成比例”的 uniform residual；不能用中等幅值 basis-shadow 替代这一反例。

同一个 `ηe₀` 还经当前实际 fixed-Neumann 与 degree-4 Bernstein matrix-free `G²P G²` 执行路径；参考分别是相同 root polynomial、同一非恒定 dyadic `D_i` controls 的 exact sparse Fraction `G²P_polyG²`，故这里测的是**实现残差**，不含两根 polynomial approximation bias。两臂各调用 36 次 Y，当前 CPU 的两个输出均为零；relative output error 均为 `1.0`，相对输入范数 residual 分别是 fixed Neumann `1.3178091`、Bernstein `1.3182687`。这些接近的数值不构成方法排序，因为 target 多项式不同；也不能与 `r_star=10/9` 直接比较，后者属于 bounded block-risk estimand，须先有从算子误差到每条风险样本的灵敏度传播。用 `||G||≤8/5`、`||P_poly||≤1` 得复合算子范数 cap `4096/625`，同一 named input 上的 exact squared residual 经有理平方根向上取整后分别进入 pointwise budget。

同时新增 `propagate_pointwise_absolute_residuals`：对明确顺序的实际 stage `j`，在当前浮点输入 `xhat_j` 上给定 absolute residual `ρ_j` 及理想 stage 的范数上界 `M_j`，以 exact `Fraction` 递推 `e_{j+1} ≤ M_j e_j + ρ_j`。拒绝缺项/错序、非 exact 数、负界、uniform scope 标签和格式错误的 SHA-256。report 对 Y 单 action 与两种完整 `G²P G²` composite 各给一个 `pointwise_named_rhs` row，绑定 named-input、operator-chain、controls 和 residual hash；reader 只检查声明格式并组合调用方给出的上界，**不验证 residual 的 outward 性或 hash 所指事实**。v11 同时保留次正规 RHS 与 seeded complex normal RHS 两组，同一 RHS 的固定 Neumann / Bernstein arms 共用 input/control hashes。次正规 case 中每臂 36 个 Y callbacks、4 个 G actions 和每个 G 的四种分项视图均逐项保存精确残差平方、输入/输出 SHA 与归一化残差；两方法只有首个 Y、首个 G 及首轮分项非零，其余 action 输入已为零。首个 G 的 `2/5*x` 项残差 / 初始 RHS 范数为 `0.4000000`，`6/5*Y(x)` 组合项为 `0.6480741`；相对于已舍入 Y 输出的局部乘 `6/5` 残差为 0，两已舍入项相加的加法残差也为 0，G 端到端残差是 `1.0295630`。分项误差向量相干叠加，标量范数不得直接求和；G total row 独立校验完整 ideal action。Y 与 `6/5*Y(x)` 组合项也重叠，传播时不可重复累计。normal case 是 seed `20261203`、192 个 complex128 分量、binary64 Euclidean norm 归一到 1 的合成 RHS；每种方法均有 36/36 个非零 Y 输入和 4/4 个非零 G 输入，full exact-polynomial residual / input norm 分别是 fixed Neumann `5.5432×10^-16`、Bernstein `5.2547×10^-16`，relative exact-target errors 是 `4.0072×10^-16` / `3.7979×10^-16`。最大 Y residual 是 `1.1117×10^-16` / `8.6158×10^-17`，最大 G residual 是 `1.3896×10^-16` / `1.3762×10^-16`。对数图因此能同时显示次正规灾难性 underflow 与 normal-range舍入噪声。两根的 exact polynomial targets 不同，不能从这组误差差异推导方法优劣；这些 callback residual 是点态 CPU 观察，不是 outward bound。它只表明普通 RHS 的外层路径保持到舍入量级并激活全部 Y/G calls；`D_i`、`K/P`、root recurrence、最终 reduction 的单项误差仍未被拆开，full end-to-end receipt不是 per-primitive uniform ledger。不得解释成诱导算子范数，也不得进入 uniform reducer或直接与 `r_star=10/9` 比。文字流：`two named RHS scales -> exact Fraction Y/P_poly/G²PG² -> both matrix-free arms -> overlapping Y/G/component traces -> exact end-to-end residual + logarithmic figure -> pointwise named-RHS receipt -> stop before internal-ledger and physical-risk inference`。

![次正规与 normal complex RHS 的 D11 full-smear 点态误差对照](local_learned_smear_subnormal_domain_20261203_v11/full_smear_pointwise_residual.png)

定向测试 `5 passed`（binary64 exact-floor、normal-range `Y` 探针、tiny/normal 两 RHS 的两种 full-smear exact target、G 项级误差和误差递推负控），诊断及测试 `py_compile` 通过；v11 report source SHA-256 绑定 canonical Y、两种根执行器、normal RHS seed/contract、控制/reference builder、pointwise composer 与两个测试，README/summary/两张 PNG hashes 已复核。normal RHS 每个 RHS/method pair 都断言同名输入和 controls 的 SHA 一致；tiny RHS 的首轮 term residual 与完整 G residual 的已知解析值一致；normal RHS 的全输出非零且 36 Y / 4 G 均有非零 residual。复现入口为 `PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_subnormal_domain.py tests/test_optimize_local_learned_smear_pointwise_error_budget.py`。初次不设置 `PYTHONPATH` 的 pytest 收集失败属于入口路径问题，不是测试断言失败。

下一步基于已激活完整链的 normal complex RHS，将 `I−Y`、`U/E/Z`、`D_i` 乘法、`K/P` 累加、root recurrence、每个 `G` 的两项乘法与加法、最终 reduction 逐个 instrumentation。必须将共享 Y 节点建成显式 DAG，以 exact Fraction 或经验证 outward interval 生成 local residual vectors，不可把重叠 action norm 粗暴相加；按解析 operator cap 传播 vector error，并与 v11 已有 end-to-end exact target residual 交叉闭合。负控应覆盖 stage 丢失/重排、shared-node 双计、hash mismatch、complex real/imag permutation、underflow/overflow 和 outward rounding 方向。再扩展多个随机种子、幅值/稀疏度与控制场；据此提出可验证的 finite dynamic-range 合同和 absolute underflow 项。不得把单 RHS 的 norm residual直接与 `r_star=10/9` 比；只有把残差经真实 bounded block-risk 的 loss/normalization sensitivity 传播为 risk-unit 误差后，才可与预注册 calibration margin 比。只有 receipt 指向 source-bound 实际 GPU/MPI kernel 且覆盖训练/评估所有 RHS 时，才重开生产 gate；D11/D06 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 正常量级 RHS 的非重叠宏阶段误差账本

针对上段“Y/G callback trace 与端到端误差有重叠、不得相加”的缺口，新增 [`local_learned_smear_macro_error_ledger.py`](local_learned_smear_macro_error_ledger.py)、定向回归 [`../../tests/test_optimize_local_learned_smear_macro_error_ledger.py`](../../tests/test_optimize_local_learned_smear_macro_error_ledger.py) 和[图文报告 v1](local_learned_smear_macro_error_ledger_20261203_v1/README.md)。输入复用 v11 的 `4³` identity-link、`NCOLOR=3`、seed `20261203` normal complex RHS 与非恒定 dyadic controls；新旧报告的 named-input/control SHA-256 完全一致。fixed-Neumann m=4 与 Bernstein/Clenshaw d=4 保留各自 exact polynomial target，均调用 36 次 Y，且分阶段 trace 输出与原 `G²PG²` matrix-free 路径 byte-for-byte 一致。

把 runtime 的每个 complex128 分量按其实际 binary64 值精确转为 dyadic `Fraction`；左侧 `G²`、中间 `P_poly`、右侧 `G²` 的理想作用则使用 exact sparse Fraction operators。由此逐向量定义 `δL=G²_hat(x)-G²(x)`、`δP=P_hat(xL_hat)-P_poly(xL_hat)`、`δR=G²_hat(xP_hat)-G²(xP_hat)`，并验证

`final_hat-G²P_polyG²x = G²P_polyδL + G²δP + δR`

在两个方法臂的每个复分量上都精确相等（identity remainder 的 exact squared norm 均为 `0/1`）。图左画三个已传播的 residual vectors 与总端到端 residual；图右将精确向量和范数与三项 L2 norm 的 triangle envelope 对照。Fixed Neumann 的总 residual 上界是 `5.54321262928513e-16`、triangle upper `6.74547624959737e-16`；Bernstein 分别为 `5.25470750973993e-16`、`6.32210782266532e-16`。这些只描述各自多项式目标下、单个正常 RHS 的 CPU 浮点实现误差，不比较两种近似根的 bias，也不意味着一种方法优于另一种。

图文流程：`v11 同名 RHS/controls hash -> trace 左 G² -> exact P_poly residual on actual left output -> trace右 G² -> exact propagated vector identity -> total norm 与 triangle envelope -> 保留内部 P primitive 和生产 GPU/outward receipt`。账本绑定 exact Y/G²/P sparse matrix、根多项式系数、controls、named input、layout 和源码的 operator-chain hash；负控确认漏记右侧 residual 或误用 `G²δL` 而非 `G²PδL` 都留下非零 exact remainder。宏账本及相邻 subnormal、pointwise composer、fixed-Neumann、Clenshaw、odd-factorization 六组回归 **38 passed**，`git diff --check` 通过；扩展后的 report source hashes `9/9` 与 README/summary/两张 PNG/SHA manifest artifact hashes `4/4` 均匹配。图中精确算术标签来自 outward 到 30 位小数的平方根上界。测试使用 CPU identity-link fixture；不是 production SU(3)、GPU/MPI、uniform residual 或 D06 risk 证据。

**继续边界：**宏阶段的 end-to-end 误差已经按顺序拆分；P 内部则先由下节拆成四个 branch residual 和一个 accumulation residual。仍需在 Bernstein shared-root factorization 上继续细分 branch residual：按实际调用顺序记录 Y callback、U/Z 组合、Clenshaw recurrence、`D_i/K` operations 的 exact-target local residual vector，并沿依赖传播到对应 branch residual；共享节点按输入/算符 hash 去重而保留 call count。随后复用同一 RHS/control 做 fixed-Neumann 对照，添加漏 stage、错序、重复计共享节点、hash mismatch、complex real/imag permutation、underflow/overflow 与 outward rounding 方向负控，并把 final reduction residual 单列。禁止用局部 residual norm 直接相加；先对向量做精确传播，再取总 norm。直到出现真实 source-bound kernel 与向外舍入 receipt，仍不得升级 D11/D06 `NOT_READY/UNCERTIFIED`、不得设置 `physical_score`、sealed inputs 继续关闭。

#### 2026-12-03 D11 P 阶段四分支与累加的非重叠误差账本

在上一小节的宏阶段账本内继续展开 `P_poly`，新增同一诊断程序的 instrumented branch replay、第二张图 [`local_learned_smear_macro_error_ledger_20261203_v1/p_branch_error_ledger.png`](local_learned_smear_macro_error_ledger_20261203_v1/p_branch_error_ledger.png) 和对应 regression。P 的 exact sparse target 拆成 `R0 D0 R0`、odd shared-root `Q K Q`、`R2 D2 R2`、`R4 D4 R4` 四个矩阵，四者 exact sum 与 `_exact_polynomial_smear` 一致。对相同的已舍入左输入 `xL_hat`，每个实际 branch output 减去其 exact Fraction branch target 得到单独 residual；再定义 `epsilon_acc=P_hat(xL_hat)-Σ branch_hat_i`，单独捕捉真实 branch accumulation rounding。于是

`δP = ε_R0 + ε_odd + ε_R2 + ε_R4 + ε_acc`

按 exact Fraction 向量逐分量成立；再将五个 residual 分别经 exact 右 `G²` 传播，其向量和精确等于宏账本的 `G²δP`。两个方法的 P branch replay 都 byte-match 原 P production path；P stage 使用 32 次 Y callback，宏路径总计 36 次。为做核对，每臂额外执行一次 36-call full byte-match 和一次 32-call instrumented P replay；这 68 个诊断 replay callbacks 不计入每臂 36-call production-path action contract。

图文结果：`P exact branch operators -> 同一 xL_hat 上实际 branch vectors -> 五项 pointwise residual -> exact G² propagation -> 与 macro G²δP 核对 -> exact vector norm / triangle envelope`。经右 G² 后，fixed-Neumann 的 P 总向量 residual 上界为 `2.99071245667893e-16`、五项 norm triangle upper 为 `5.5057393093472e-16`；Bernstein 分别为 `2.82904709662341e-16` 与 `5.10372536643717e-16`。四个 branch residual 与累加 residual 的各自范数和向量 hashes 存在 `summary.json`，图中也单独显示 R0（log 轴延至 `5e-18`）。注意 triangle upper 是保守标量界；实际总误差由 residual vectors 先相加后取范数。当前 two methods target polynomial 不同，数字只测各自 exact polynomial target 下的 runtime arithmetic，不作 approximation 或物理方法排名。

宏 residual identity、P branch identity 和 `G²δP` identity 均精确闭合；漏右阶段、误把 `G²PδL` 传成 `G²δL` 两个负控均给非零 remainder。相邻六组 CPU 回归 **38 passed**；source hashes `9/9`、README/summary/两张 PNG/SHA manifest artifacts `4/4` 匹配。完整 primitive 还未拆开：odd branch 把 root recurrence、Y/U/Z、局部 D1/D3 和 K construction 合并在一起；even branches 也仍将 Y 与 D_i multiplication 合并。下一轮依照上段先对 Bernstein shared-root branch 建 operation DAG，并把每个 exact local residual vector 经剩余 operator sequence 传播，再复用同一输入做 fixed-Neumann 对照及缺失/重排/shared-node double-count/hash/layout/overflow 等负控。该 CPU identity-link fixture 不提供 outward GPU/MPI residual，不改变 D11/D06 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-03 D11 odd shared-root `QKQ` primitive-DAG pointwise ledger

新增 [`local_learned_smear_primitive_dag.py`](local_learned_smear_primitive_dag.py)、回归 [`../../tests/test_optimize_local_learned_smear_primitive_dag.py`](../../tests/test_optimize_local_learned_smear_primitive_dag.py) 与[图文报告](local_learned_smear_primitive_dag_20261203_v1/README.md)。在既有 `4³` identity-link canonical `Y`、同一个 normal complex RHS、同一组非恒定 dyadic controls 上，逐操作追踪 fixed-Neumann 与 Bernstein/Clenshaw odd `QKQ` 分支。节点包括每次 `Y` callback、`U/Z` 组合、root recurrence 的 scalar/multiply/add/subtract、`D1/D3` 与 `K` 累加；每个运行时 binary64 输出/输入转成精确 dyadic `Fraction`，定义局部残差并沿后续 exact linear maps 传播。trace 顺序、parent/output/operator、layout 和输入摘要都有 hash；共享 node 以 node ID 复用，不把同一个节点 residual 当作第二个 action 重复加入。

![Odd shared-root primitive-DAG 残差与传播贡献](local_learned_smear_primitive_dag_20261203_v1/odd_branch_primitive_dag.png)

fixed-Neumann trace 60 个节点（含 RHS 和初始 recurrence seed），Bernstein 92 个；两臂各有 16 次 root 内 `Y` 与 4 次 K 内 `Y`，odd 分支共 20 次，另以原 P runner replay 核对完整 P 共 32 次 Y callback。两种 tracing 输出都与已有 odd branch byte-for-byte 相同；全部每节点传播向量精确和逐分量重组为原 `QKQ` exact target residual，remainder 为 `0/1`。本次 RHS 下 fixed-Neumann root residual norm `2.4631e-16`、odd-branch `8.7595e-17`；Bernstein root residual `1.7148e-16`、odd-branch `6.3128e-17`。两根对应不同 exact polynomial target，这些点态舍入残差不是近似 bias 比较，不能据此排序物理 smear。

图上上排按各自 recurrence 的实际节点次序分开展示 local residual 与传播到 branch output 的向量贡献，下左比较 root/整支 residual norm，下右比较节点类别数；不同算法的 operation index **不作逐点横向对齐**。负控确认漏掉一个非零局部误差、重复加入同一个 residual、交换 `D1` 与 `Y`、重排 node、伪造 operator/parent hash、交换复数分量、改 layout、把 pointwise 冒充 `uniform_operator_norm`，或将 `sqrt(norm²)` 向下圆整都会被检出。另有两个 Y 动态范围夹具：最小正 binary64 subnormal 输入的单次 Y 输出为零，而 exact target residual/input ratio 平方精确为 `7/24`；`float64 max/8` 有限输入产生非有限 Y 输出（summary 记录 Inf/NaN 个数）并被 recorder 拒绝。相邻七组 Optimize 回归 **41 passed**，`git diff --check` 通过；本报告逐项绑定 10 个 source hash，README/summary/PNG 的 `SHA256SUMS` 可复验。

这是 one-RHS、CPU identity-link 上“观测后 exact-Fraction 记账”，**不是 outward rounding receipt、不是全 RHS 算子范数**。单次 Y under/overflow controls 是范围反例，不是 runtime error bound。它也未拆 Y callback 内部的周期 shift、link matmul、分量加法和 `(K+5I)/12` 归一；尚未覆盖三个 even P branches、outer G、P accumulation/final reduction 的每个算术 primitive、生产 SU(3)、GPU/MPI 或 D06 risk 单位。下一步把本 DAG recorder 扩至 R0/R2/R4 与 outer G/final accumulation，并建立 canonical Y callback 的内部算术 node；共享输入哈希只标记同一实际 node，不抹去独立调用。沿用 exact vector propagation 和错序/重复/遗漏/layout/range controls，再扩多个 seed、稀疏度、幅值以设计明确 dynamic-range 条件与 absolute underflow allowance。任何 physical risk 对照仍须先有 loss/normalization sensitivity receipt；D11/D06 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-03 D11 完整 `G²PG²` 路径的 pointwise primitive-DAG ledger

新增 [`local_learned_smear_full_primitive_dag.py`](local_learned_smear_full_primitive_dag.py)、回归 [`../../tests/test_optimize_local_learned_smear_full_primitive_dag.py`](../../tests/test_optimize_local_learned_smear_full_primitive_dag.py) 与[图文报告](local_learned_smear_full_primitive_dag_20261203_v1/README.md)。从上一节 odd `QKQ` DAG 扩展到左右各两次 `G`、`P` 的 `R0 D0 R0` / `R2 D2 R2` / `R4 D4 R4` / odd `QKQ` 四分支和按生产次序的四次加法。逐节点 runtime binary64 仍精确转为 dyadic `Fraction`；local residual vectors 沿实际有向 DAG 的 exact sparse rational maps 向右传播，不把各节点/阶段的 norm 直接相加。

两方法臂均执行 36 次 Y callback（P 中 32、左右 `G²` 合计 4）；逐字节等于现有完整 matrix-free `G²PG²` runner，也逐字节等于 instrumented P branch replay。fixed-Neumann 有 96 条 DAG 记录、Bernstein/Clenshaw 有 128 条（包括 input 和 zero seed）；其中 32 个 Y callbacks 独立 trace，`R2 D2 R2` 内另 4 个调用合并在一个复合节点。固定输入的完整精确目标 residual L2 向外十进制上界分别为 Neumann `5.5432126293e-16`、Bernstein `5.2547075098e-16`；两者 exact vector closure remainder² 都是 `0/1`。两多项式目标不同，该数值是各自 target 下的 CPU舍入账本，不是方法 bias 排名。

图按传播到完整输出的向量贡献分出 outer-left `G²`、四个 P 分支/累加、outer-right `G²`，以及 end-to-end residual。文字流：`同名 RHS / controls / Y -> left G² -> P 四支按原顺序执行并累加 -> right G² -> exact rational G²PG² target -> 每个 local vector residual 精确传播 -> 分组向量和逐分量闭合 -> 与现有 full/P runner byte replay`。负控删首记录、重复末记录和交换相邻节点均拒绝；artifact SHA-256 `3/3`、source SHA-256 `9/9` 与 runner/test 中的逐文件复核绑定。

回归 `PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_full_primitive_dag.py tests/test_optimize_local_learned_smear_primitive_dag.py --tb=short`：**4 passed in 31.44 s**；`py_compile` 和 `git diff --check` 通过。该扩展推进了 P 及 G² 的阶段覆盖，但仍是单 normal RHS、CPU identity-link、观测后精确记账；不是 outward rounding、输入/RHS uniform operator bound 或 GPU/MPI 证书。`R2 D2 R2` 因含两个无理 `sqrt(6)` factors 作为整体与有理 `6 A D2 A` 目标比较；它的内部四个 Y callback 已计数但局部传播尚未拆分。每个 canonical Y callback 内的 periodic shift、link multiply/add、stencil reduction 与 `/12` 归一也仍合并，尚缺多 seed/稀疏度/幅值范围和 absolute underflow allowance。下一轮先把 Y 内部 reduction 与 R2 复合项变成含显式系数转换残差的 DAG（保留逐调用和共同输入 hash），以 `sqrt(6)` 的二次域或显式 coefficient-conversion vector 解决精确账本，再增加预冻结的 dynamic-range stress；要比较 SLSQP/strong baseline 或 D06 bounded block-risk，仍必须先有 risk-unit sensitivity 与生产 source/GPU receipt。保持 D04/D06/D11 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。


### 2026-12-03 canonical Y callback 的点态 primitive DAG

继续完整 `G²PG²` 账本中“Y callback 内部尚未拆分”的边界，新增 [`local_learned_smear_y_stencil_primitive_dag.py`](local_learned_smear_y_stencil_primitive_dag.py)、回归 [`../../tests/test_optimize_local_learned_smear_y_stencil_primitive_dag.py`](../../tests/test_optimize_local_learned_smear_y_stencil_primitive_dag.py) 与[图文报告 v4](local_learned_smear_y_stencil_dag_20261203_v4/README.md)。在 `4³` 周期边界、identity SU(3) links、全 1 系数、一个固定 normal complex RHS 上，把先前的 Y 原子节点拆成 6 个精确位移、6 个 forward/backward link action、6 个系数乘法、6 个按源顺序累加，以及独立的 `5I` 缩放、相加和除以 12。direction 映射、周期移位符号及场布局先由 exact permutation 对照 `features.shift`；整体输出再与仓库 `kernels.apply_kernel` 和 `_matrix_free_y` 逐字节核对。identity link/全 1 系数下，link 和系数 action 是精确恒等映射，故这些 primitive 的 residual 为零；这不是对一般非平凡 SU(3) 链接的舍入评估。

同一输出的每个 local binary64 residual 都按 exact dyadic Fraction 表示，沿剩余 exact rational maps 传播成向量；各 primitive 分组先做向量和，之后才取 L2 norm。图中的各组为：field shift `0`、identity-link matmul `0`、coefficient multiply `0`（三组均为精确零，不以伪造的非零 log-bar 表示）；ordered stencil accumulation `2.18376e−17`，乘 `5I` `2.00986e−17`，加 `5I` `2.54041e−17`，除以 12 `3.38109e−17`，full Y residual `4.94799e−17`。28 条 trace 记录（含 input），分组传播向量与完整 exact-target residual 向量逐分量一致，closure remainder² 为 `0/1`。负控漏 final division、交换 trace rows 和修改 operator hash 均被拒绝。图文流：`named RHS -> periodic shifts -> link products -> coefficient products -> ordered stencil accumulation -> multiply/add 5I -> divide by 12 -> exact rational Y target -> propagate and regroup local residual vectors -> exact closure`。

定向测试 **3 passed in 0.60 s**；py_compile、`git diff --check` 通过。报告 source hash `9/9`、manifest artifact hash `4/4` 匹配；图已检查，exact-zero 组明确标作 exact 0。此处是单 RHS、CPU identity-link 特例及事后 exact-Fraction pointwise 账本；它没有一般复数 SU(3) link matmul trace、nonconstant coefficient rounding、outward rounding、uniform operator-norm bound、underflow-domain 合同、GPU/MPI receipt 或 risk-unit propagation。`physical_score=null`，D11 与 D06 仍为 `NOT_READY/UNCERTIFIED`，sealed data closed。

**下一步（限定为一个更一般的 CPU 夹具，不扩同族面板）：**将同一 recorder 推广到一个空间变化、可解析构造的非平凡 SU(3) link 夹具（例如嵌入 SU(2) 有理旋转块 `[[3/5,4/5],[-4/5,3/5]]` 和第三颜色 1），并采用非恒定、有理或 dyadic 的系数场；为 link matmul、dagger/shift 和系数乘法写出与实际 float64 次序一致的 primitive residual map。至少用两个 RHS 检查 layout/conjugation 与 byte replay，加入方向错置、共轭错误、系数哈希错、遗漏局部乘法、动态范围 underflow/overflow 负控，报告逐组图及完整文字流程。此任务仍只建立 CPU source replay 与点态账本；若无法用有限诊断证明所有输入的统一上界，应把 uniform claim 明确标为不可识别/未认证，不能把点态残差外推为 GPU `epsilon_num` 或 D06 risk 证据。其后再以 producer-owned binary64 outward residual receipt 为入口接 GPU kernel 与 SLSQP/strong-baseline paired risk；不得解封数据或改 READY gate。

### 2026-12-03 D11 Y-stencil primitive DAG：稠密复数 SU(3) 与共轭控制

上一节列出的“推广到非平凡 SU(3) links”已完成；当前复核版本为 [local_learned_smear_y_stencil_primitive_dag.py](local_learned_smear_y_stencil_primitive_dag.py)、[回归测试](../../tests/test_optimize_local_learned_smear_y_stencil_primitive_dag.py) 和[图文报告 v7](local_learned_smear_y_stencil_dag_20261203_v7/README.md)。夹具在周期 4³、3 colors 上空间与方向变化，按
\[
U_d(x)=\mathrm{diag}(i,-i,1)\,R_{12}(s)\,R_{23}(-s)\,R_{13}(s)
\]
构造；每个 Rij 是嵌入两颜色子空间的有理旋转，c=3/5，s=±4/5。因此 Ud(x) 是稠密复矩阵，严格满足 SU(3) 的幺正性和 determinant-one 条件（binary64 检查的最大差在舍入量级）。site coefficient 在 {1/4,1/2,3/4} 中周期变化。exact target 用有理复数 (Re,Im) sparse map 表示，且明确保留 apply_kernel 中 K accumulator starts at I：(K+5I)/12=(6I+six neighbor terms)/12。

同一逐原语 DAG 现在逐项处理 periodic field shift、forward U(x) color matmul、backward U†(x−μ) color matmul、a(x) / b(x)=a(x−μ) 系数乘法、六项按源顺序累加、5I 缩放与加法、除以 12。两个独立 normal RHS seed 20261203/20261204 均与仓库 kernels.apply_kernel 和 _matrix_free_y byte-for-byte 一致；各自 28-row trace 的每个 local binary64 residual 转成 exact dyadic vector 后，经后续 exact complex-rational maps 传播，分组向量和与完整 exact-target residual 逐分量相同，remainder²=0/1。主 RHS 的 full residual L2 outward decimal upper 是 4.94038e−17，第二 RHS 是 5.29893e−17。主 RHS 分组 norm：shift 0、complex SU(3) link matmul 9.15354e−18、nonconstant coefficient multiply 4.82358e−18、ordered stencil accumulation 1.55279e−17、乘 5I 2.00986e−17、加 5I 2.67953e−17、除以 12 3.44414e−17。图中的各组是传播后误差向量分别求范数；标量组 norm 不可直接相加，full residual 来自向量和。

新增共轭负控：用同一 shifted vector 分别作用 U†(x−μ) 与错误的 Uᵀ(x−μ)；精确向量输出不同，报告为 missing_backward_conjugation=DETECTED。缺 final division、trace swap、operator-hash mutation 也都 fail closed。SU(3) link 的 numerical unitarity/determinant、非恒定系数取值和两个 RHS 有专门回归。定向测试 4 passed in 1.02 s；py_compile、git diff --check 通过。报告 source hashes 9/9、artifact manifest 4/4 匹配，图已目视核对。

这把 CPU fixture 从 identity links 推进到了稠密复数颜色混合，并验证了 dagger/共轭和 exact target decomposition；仍然只是两个输入向量、人工有理 SU(3) family、after-the-fact exact-Fraction pointwise accounting。它不是 all-RHS uniform operator-norm residual、不是 outward rounding proof，也不是生产 gauge source、设备 kernel、GPU/MPI、dynamic-range safe、训练后系数域覆盖或 D06 bounded block-risk evidence。状态仍 NOT_READY/UNCERTIFIED、physical_score=null、sealed inputs closed。

**下一步（优先理论 closure，而非继续堆 fixture）：**给 source-bound complex128 CPU callback 写一份 explicit-operation-count 的 componentwise roundoff envelope：分开 complex 3×3 matmul、实系数乘法、stencil add chain、5I add 与 /12；明确 unit roundoff、FMA/BLAS reduction order、无溢出的系数/输入域，以及 subnormal 下必须加入的 absolute underflow allowance。再把 componentwise envelope 经 exact Y/G/P/G² maps 转为 all-input induced-norm bound，并用 randomized RHS 和最坏符号/phase vectors 寻找违反界的反例；反例优先于扩样本。若 BLAS reduction contract 或输入动态范围无法冻结，就写清不可认证并返回 ABSTAIN，不将两个点态样本或 CPU envelope 外推到 GPU。生产 source-bound outward receipt、同 RunSpec 的 learned-W/SLSQP/degree-4 Chebyshev paired bounded block-risk 比较仍分别开放。


最终版本的完整 Optimize 回归：`python -m pytest -q tests/test_optimize*.py --tb=short`，**484 passed in 176.65 s**（包含稠密复数 SU(3) Y primitive-DAG 测试）。此前 483 项是在添加 dense-color fixture 回归前的结果，现以 484 为当前计数。仍仅为 CPU/software 回归，不改变 D04/D06/D11 的生产证据门。

### 2026-12-03 D11 canonical Y 的条件型 componentwise roundoff envelope

沿“先理论 closure、再扩 fixture”的要求，新增 [`local_learned_smear_y_roundoff_bound.py`](local_learned_smear_y_roundoff_bound.py)、[定向测试](../../tests/test_optimize_local_learned_smear_y_roundoff_bound.py) 和[图文报告 v2](local_learned_smear_y_roundoff_bound_20261203_v2/README.md)。对象是已有 source-bound `apply_kernel` / `_matrix_free_y` callback 的 binary64 算术顺序；非零系数上界冻结为 `3/4`，link fixture 是前节同一空间变化的 exact-rational SU(3) family，维度 `4³×3`。对每个输出实分量的三项复点积计 6 个实乘和 5 个加/减，使用 `gamma_11=11u/(1−11u)`，其中 `u=2^-53`；复点积同时加上 11 次舍入的半最小次正规数误差，并将 `sqrt(6)`、整体 `sqrt(6V n_rhs)` 因子显式写入 L2 包络。所有常数和链接转换半径以 Fraction/Decimal 向上取界；精确有理链接转存储 complex128 的每站 Frobenius 半径也计入，不把 link serialization 差误认成 matmul rounding。

对 exact source，令 `T_d` 是带 unitary link 的周期平移，`A_d` 为 `0<=a_d(x)<=3/4` 的乘法算子；则
\[
Y=\frac{6I+\sum_{d=1}^3(A_dT_d+T_d^\dagger A_d)}{12},\qquad
\mathrm{spec}(Y)\subset[1/8,7/8].
\]
因此 `U=4Y(I−Y)` 的谱落在 `[7/16,1]`，degree-4 Bernstein `Q4` 是收缩；对 `0<=D_i<=I` 的非对易局部 controls，`||K||<=49/32`、`||P||<=6305/2048`、`||G||<=29/20`、`||G²||<=841/400`、`||G²PG²||<=891881341/65536000`。从 `Y` affine residual `alpha||x||+beta` 沿 `Q4` Clenshaw 递推、`P` 四支与外层 `G²` 作 exact-map composition，得到**仅 Y callback 来源**的完整夹层贡献 `alpha=5.3289616775381e−13`、`beta=5.8154912981734e−319`（每单位输入 norm及绝对项）。这个传播把 callback 输入范数经过 map 逐步放大，并没有把不同阶段残差的 scalar norm 当成向量相消/同向的替代证明。

同一 callback 在 25 个 case 上作精确 dyadic input/output、rational target residual 的范数对照：3 个随机 RHS seed × 5 个 `2^k` 动态范围 `k={−500,−200,0,200,500}`，另加两组 checkerboard/复相位向量。25/25 未超过条件包络，最大 `observed residual / envelope = 0.041846`。`4³`、单 RHS 下 Y 回调包络 `alpha=1.63220867695046e−15`、`beta=3.04569197490337e−322`。图左展示 exact residual / bound 对输入尺度和相位；图右展示相对项与绝对 underflow 项的尺度分离。

![条件 Y callback roundoff envelope 与随机/相位反例筛查](local_learned_smear_y_roundoff_bound_20261203_v2/roundoff_envelope.png)

文字流：`exact SU(3) rational source + a<=3/4 -> Y 谱界 [1/8,7/8] -> 三色 3-term complex dot 的 gamma_11 -> link storage conversion + real multiply + 六个有序 add -> 5I 与 /12 -> alpha||x|| + beta underflow term -> exact Y/G/P/G² operator caps 下传播 callback-only residual -> 随机/相位/跨幅值精确残差反例筛查 -> BLAS contract 未冻结则 ABSTAIN`。测试 **3 passed**，`py_compile`、图像目视和 `SHA256SUMS` 均通过，25 个样本分母 `25/25/0/0`（planned/within-bound/failed/abstained）。

**边界必须保留：**这是以“每个实 dot 分量最多 11 个正确舍入 primitive”的 3-term complex BLAS contract 为条件的解析模型；本机 `numpy.show_config()` 只记录了实际 backend，不保证生产 dispatch 的 reduction tree、FMA、threading 或 GPU 实现。因此 `runtime_uniform_receipt=false`。外层 Clenshaw 系数转换/axpy、`D_i` 乘法、P branches accumulation 和 G arithmetic 的运行时舍入仍未加入，callback-only bound 不是完整 `G²PG²` runtime certificate。25 点通过只能尝试证伪，不能证明任意 RHS。下一步先锁定 producer/runtime 的 BLAS 或设备操作合同；若不能锁定，保持 ABSTAIN。若合同可锁定，再把剩余外层 primitives 也写成 outward vector/operator receipts，并先用实际 loss/normalization 的 sensitivity 把 operator residual 传播到 bounded block-risk 单位后，才允许与已冻结 `r_star=10/9` 比较。不得由此改 degree-4 Chebyshev strong baseline、SLSQP comparator、estimand、sealed-data 门或 `NOT_READY/UNCERTIFIED`；`physical_score=null`。

新增本节后完整 Optimize CPU 回归为 `python -m pytest -q tests/test_optimize*.py --tb=short`，**487 passed in 175.46 s**；包含 484 项既有回归与本报告 3 项定向 envelope/传播/manifest 检查。此结果仍不执行 GPU/MPI，也不触发 D06/D11 生产门。

### 2026-12-03 D11 完整 factorized `G²PG²` 条件舍入账本

本节修正并扩展上一节的 callback-only envelope。源代码复核确认根迭代实际构造 `Zx=2*[4*(Y(x)-Y(Y(x)))]-x`；旧 callback-only 公式曾写成 `Y(I-Y)`，虽然在粗 callback-only 常数下相同，但不能据此替代逐节点账本。另发现上一版对 `Decimal.sqrt()` 指定 `ROUND_CEILING` 不能保证向上舍入，且固定绝对小数网格会错误放大 `2^-500` 量级范数。现以量级自适应的整数平方根有理上界修复。

新实现 [`local_learned_smear_total_roundoff_envelope.py`](local_learned_smear_total_roundoff_envelope.py)、回归 [`../../tests/test_optimize_local_learned_smear_total_roundoff_envelope.py`](../../tests/test_optimize_local_learned_smear_total_roundoff_envelope.py) 与[图文报告 v1](local_learned_smear_total_roundoff_20261203_v1/README.md)把同一个 `E=alpha||x||₂+beta` 逐节点传播到 `G -> G -> P -> G -> G`。完整 source order 为 `R0 D0 R0`、`R2 D2 R2`、`R4 D4 R4`、`Q4 K Q4`；两个 Q4 各有 4 个 Z，K 有 4 次 Y，偶分支有 12 次 Y，外层 G 有 4 次 Y，总计 36 次。`R2` 两侧分别计入存储后的 `sqrt(6)` 缩放，绝不把实际两次乘法并成一次浮点操作。`A=I-Y`、`K` 和 Clenshaw 每个阶段的外层 add/sub/scale、`D_i` pointwise multiply、P 的有序 partial sum 及四次 G 加法均进入误差公式。只采用捕获的 float64 `D_i` bits 作为此算术 target；plaquette/feature/logistic 参数到 D_i 的生成误差仍在外。

对每个节点保留其 exact-map norm cap `N` 与 affine error `(alpha,beta)`。加法 local term 使用 `u(M1+M2)+h`，其中 `Mj=(Nj+alpha_j)||x||+beta_j`，`h=2^-1075 sqrt(2*3V*n_rhs)` 向外取界；系数乘法加入存储系数转换误差和一次 binary64 rounding；乘 2/4 的二进制缩放在有限域内精确。`sqrt(6)` 的 stored-float 转换误差以 `|s_hat²-6|/(s_hat+12/5)` 有理上界。谱界 `Y∈[1/8,7/8]` 给出 `||K||<=25/32`；正 Bernstein partition 与 `D4=I` 给出 `||P||<=1`；`||G||<=29/20`。组合后 conditional all-input 仿射界为 `alpha≈4.569408e−12`、`beta≈7.658018e−319`。在每个 array stage `<DBL_MAX/2`、Y callback 输入 `<DBL_MAX/16` 条件下，解析得输入 2-norm cap `≈9.2826e305`。同一路径的 callback-only contribution 为 `alpha≈4.300799e−13`，故当前外层舍入模型约占总 affine 系数的 91%。这些是精确有理数组合后显示成十进制的**条件值**，不是原生 runtime receipt。

![D11 完整条件舍入界与点态反例筛查](local_learned_smear_total_roundoff_20261203_v1/total_roundoff_envelope.png)

图左比较全链 Y-callback-only contribution 和 callback 加外层算术的 `alpha`；图右对照 exact Fraction 全链 target 下的一个 seeded identity-link CPU RHS。观测 residual 上界 `≈1.741084e−16`，模型 envelope `≈4.569408e−12`，比值 `≈3.8103e−5`，说明此点未证伪 envelope，但不能验证 all-input rounding theorem。定向 `Y envelope + total envelope` 回归 **7 passed**；本轮完整 `python3 -m pytest -q tests/test_optimize*.py --tb=short` 为 **491 passed in 191.18 s**。完整链 runner 报告 36 个 Y actions，图像与 source/artifact SHA 均核验。

运行合同仍是显式假设：每个三项 complex color dot 的每个实分量最多 11 个 correctly-rounded primitive，渐进次正规数，有限中间量；complex array `/12` 采用每实分量至多 `2u+2η` 的局部预算。本机 NumPy 2.5.1 的单元素反例确实超过 `1u`（`x=0x1.c230e4c91c231p-4`，结果 `0x1.2c20988612c20p-7`，exact division 直接舍入为 `0x1.2c20988612c21p-7`），所以旧单次除法项被移除。不过 `2u`、BLAS reduction/FMA/threading、真实生产 dispatch 与 GPU 算子仍无 producer attestation。报告只给 bounded-domain nonlinear affine output-error，不能重命名为线性诱导算子误差或 D06 `epsilon_num`。

**下一步不是再扩随机 RHS。**先做最小的 source-bound runtime receipt：冻结复数 matmul 的 reduction/FMA 路径、scalar divide/rounding、FTZ/DAZ、dtypes、布局和输入域；对所有 callback/stage 输出保存 outward residual 或证明性 primitive contract，reader 从同一个 source snapshot 对账。若 runtime 不能冻结，继续 `ABSTAIN_RUNTIME_CONTRACT`。并行补 score-map 传播：当前 [`d06_numeric_error_bound.py`](d06_numeric_error_bound.py) 已从 C/A/f0 operand boxes 用 Fraction 导出 `q=C/(Af0)` 区间并映射到 clipped block score；实际使用必须先从生产相关函数/归一化 receipt 给出 C、A、f0 的舍入盒，任一 A 或 f0 下界不正即弃权。之后才可报告 per-block/per-arm `epsilon_num`，并核对它相对于 D06 bounded-risk gap 的保守性；不得直接将 `4.57e−12` 与 `r_star=10/9` 比较。维持 degree-4 Chebyshev strong baseline、同预算 SLSQP、并列 estimand、sealed-data closure、`NOT_READY/UNCERTIFIED` 与 `physical_score=null`。

### 2026-12-03 D06 score intervals 到 paired risk contrast 的 outward 传播

补上上一节 `q -> bounded score -> D06 risk unit` 后半段：[`bounded_block_risk.py`](bounded_block_risk.py) 新增 `bounded_block_risk_interval_hoeffding_decision`。它既收 `(n_block,3 arms,2 endpoints)` exact/rational score boxes，也直接接收 [`d06_numeric_error_bound.py`](d06_numeric_error_bound.py) 输出的 `score_interval_rows`。对每个 comparator 使用配对下界

```text
mean_lower(c - (10/9) W) = mean_b [L_c,b - (10/9) U_W,b]
```

其随机变量固定支持为 `[-10/9,1]`；trainable-W 分母使用 `mean_b L_W,b` 与支持 `[0,1]`。沿用两个 comparator 加一个共同正分母的三事件 familywise ledger，每项 `alpha=1/60`。因为 `log(60)<5`，不用浮点近似求 log；统一取保守 Hoeffding 半径 `width*sqrt(5/(2n))`，平方根由 integer `isqrt` 构造 exact dyadic 上界，端点转 binary64 向外。只有两个 paired contrast LCB 和 trainable-W 分母 LCB 全部严格为正才给 array-only pass；分母未分离时 ABSTAIN。失败 arm 仍是 `[1,1]` 且留在 block 分母。

图文诊断 [`d06_score_interval_hoeffding_20261203_v1/`](d06_score_interval_hoeffding_20261203_v1/README.md) 固定同一 deterministic 2,048-block 三臂面板，只把每格 score-box 半宽从 0 增到 0.02。数值区间误差随 `L_c-(10/9)U_W` 和 `L_W` 一起传播，图左/右两类事件统一显示在风险单位下：

![D06 per-block score interval 对 paired contrast 与分母下界的影响](d06_score_interval_hoeffding_20261203_v1/score_interval_risk_lcb.png)

该 synthetic fixture 在半宽 0 至 0.0075 时两对比和分母均通过条件数值门；从 0.01 起 Chebyshev contrast LCB 非正，familywise release 被撤销。它展示了区间误差可能如何使一个条件 PASS 转为 no-release，不是候选胜负或真实误差规模。定向 `tests/test_optimize_d06_bounded_block_risk.py` **20 passed**；覆盖 exact rational lower means、inward box uncertainty、两条对比/正分母、失败得分、array 输入及 `score_interval_rows` reader。

**剩余生产依赖仍未关门：**此 helper 的推断要求 macroblocks 独立且目标分布固定；若输入 score boxes 只是随机覆盖区间而非确定性 outward enclosure，其覆盖失败概率必须另纳入同一个 alpha ledger。当前无生产 `C/A/f0` operand boxes、canonical runtime receipt、训练后系数输入域 receipt、真实 block/dependence coverage、source identity 或 independent review，所以这里的 array-only 通过不认证 Optimize。下一步先由真实 producer 从同一 source snapshot 交付逐 arm/block 的 `C,A,f0` boxes、配对 IDs/失败分母和 numeric enclosure provenance；经 reader 验真后才能把这里的 risk-unit LCB 与 D06 冻结 `r_star=10/9` gate 接上。与同预算 SLSQP、degree-4 Chebyshev 的两条对比及 bounded block-risk estimand 均保留，仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-04 PR #6 checkout 的生产输入 preflight 复查

只按文件路径与后缀检查当前 worktree 的 `tasks/optimize_gaussian` 和 `results/optimize_gaussian`，没有加载数组内容或打开 sealed/holdout 输入。共见 9 个 `.npz/.npy/.h5/.hdf5/.nc` 归档：3 个任务目录、6 个结果目录；文件名均为 `synthetic_inputs.npz` 或 `synthetic_correlators.npz`，没有 source-bound 生产 `C/A/f0` package。此结果只描述这些仓库目录，不排除外部授权存储中存在数据。Optimize TODO 的相对本地链接 `0` 个缺失。

文本诊断：`nine named synthetic archives -> no production operand boxes or immutable source receipt in the inspected checkout -> D06 score-interval-to-risk helper remains array-only conditional -> do not promote the synthetic trainable-W/SLSQP/degree-4 comparison -> continue only after same-source paired blocks, full failure denominator, numeric-enclosure provenance, and dependence/coverage ledger arrive`。训练型局域 smear、同预算 SLSQP 与固定 degree-4 Chebyshev 的既有 CPU 对照已经保留；本次不重复 synthetic 训练或扩大 RHS 面板，因为这些操作不能替代缺失的真实 score inputs。D04 reference、D06 `r_star=10/9`、D11 全链 runtime receipt、真实 block law 与 independent review 仍是外部门；全部继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-04 D06 有界 block-risk 的 dependency-graph 染色敏感性

为避免把独立 macroblock 假设静默外推到相关链，新增 [`bounded_block_risk.py`](bounded_block_risk.py) 的显式 `dependency_chromatic_number_upper_bound=κ` 条件入口、[定向回归](../../tests/test_optimize_d06_bounded_block_risk.py)、[诊断脚本](d06_dependency_chromatic_diagnostic.py) 和[图文报告](d06_dependency_chromatic_20261204_v1/README.md)。理论依据是 Janson 的 dependency-graph Hoeffding 不等式：若 planned block 上有有效 dependency graph，分数向量的每个独立色类确为 joint-independent，且其 fractional chromatic number `χ*≤κ`，宽度为 `w` 的有界平均的单侧半径可取 `w sqrt(χ* log(1/α)/(2n))`；本报告给 2 个 paired contrast 和 1 个正分母事件各分配 `α=1/60`，用 `log(60)<5` 和整数平方根构造向外有理半径。普通 proper coloring 给出的色数是 `χ*` 的保守上界。参见 [Janson (2004), Theorem 2.1](https://www2.math.uu.se/~svantejs/papers/sj150.pdf)。现在可选的 graph-receipt reader 会结构性复核 ordered unique block IDs、score/failure-mask hashes、三臂顺序、canonical edge list、proper coloring、`κ` 和 canonical receipt SHA-256；它不认证 source hash、dependency graph 的科学正确性、color class 的联合独立性或目标分布。interval boxes 的确定性外包前提也仍需单独成立。

固定 10,000 个 synthetic paired score intervals `W=0.08, SLSQP=0.18, degree-4 Chebyshev=0.20`，只改变 `κ`。报告图左画两项 D06 paired-contrast 下界，图右画 `E[X_W]>0` 分母门：`κ=1` 的两个 contrast LCB 分别为 `0.05773/0.07773`；`κ=6` 降到 `0.00935/0.02935`，条件下仍过；`κ=8` 的 SLSQP LCB 为 `−0.00330`，联合 release 收回；`κ=32` 的分母 LCB 为 `−0.00944`，转为 abstain。所有点共用同一输入 hash，且 `dependency_graph_receipt_verified=false`。图文数据流为 `固定的合成 paired score boxes -> 变更 κ -> 三个同时单侧界 -> 分别检查两项 effect 与 W 正分母 -> 没有 source-bound graph receipt，故不作物理发布`。输出包的 source/artifact hashes 在定向测试中复核。

定向 `tests/test_optimize_d06_bounded_block_risk.py` **24 passed in 2.73 s**；新增负控核对 stale score hash 与错误 coloring 会被拒绝，而结构正确的 receipt 仍仅标为 `STRUCTURE_HASH_VALID_GRAPH_ASSUMPTION_UNAUTHENTICATED`。返回值同时显式区分 `receipt_structure_validated=true` 与 `receipt_verified=false`。`py_compile` 和 `git diff --check` 通过。该依赖假设敏感性是 CPU 合成诊断，不估计真实链的 `κ`、不认证 iid/依赖图、score-box coverage、D04 reference 或生产 optimizer。下一步由 producer 在同一不可变 source snapshot 上提供完整 planned ordered block IDs（包括失败项）、每块三臂 joint score-vector 的 dependency edges 与有来源的 graph validity / color-class joint-independence 依据；附 source-owner signature 或可复核 immutable receipt provenance、target-distribution 定义、score interval outwardness 与 coverage alpha ledger。reader 只验证结构和自哈希，不能替代这些物理/统计依据。不能交付这些 receipt 时，确认性门继续 abstain；不得从当前合成图选择一个 `κ` 冒充实际值。与同预算 SLSQP 和 degree-4 Chebyshev 的两项对照、`r_star=10/9` 及 bounded block-risk estimand 保持不变；D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-04 理论输入收敛：D04 reference、D06 风险门与 D11 算符合同

本节冻结可由现有合同确定的执行选择；不会替 production source、训练/held-out IDs、依赖覆盖或硬件 receipt 填数。

**D04 reference（主路线）**：使用独立 E-chain、candidate-blind 的 PP-even `n=0,8,16` + local A4P-odd 共享两态联合谱拟合；主窗 `t=3..8`，检查 `tmin=2,3,4` 与 2/3 态。保留 25% diagonal shrinkage、`1e-10` covariance eigenvalue floor、相对质量误差 `<=5%`、`p>=0.01`、PP/A4P 与窗口/模型位移 `<=2.5 paired SE`、无边界命中这六项现行门。第一版报告 estimand 只解释为**冻结 E-reference 下的条件 bounded block-risk**。若要外推到总体基态参考，D04 必须另给同一目标质量的联合覆盖集和谱模型 discrepancy：未重标度周期 PP 形状 `f0(t;m)=exp(-mt)+exp(-m(16-t))` 在 `m>0` 上随 `m` 单调递减，可把共同质量区间切成相邻子区间，以端点构造四时正 scale-box union；保留共同 `m` 诱导的跨时相关，不把四时拆成独立任意区间。若以 `t_ref=8` 重标度，令 `d_t=|8-t|`，则 `f0(t;m)/f0(8;m)=cosh(md_t)`，对 `m>0` 的导数为 `d_t sinh(md_t)`，单调方向由 `d_t` 决定。一般 reference `t_ref` 下，
`f0(t;m)/f0(t_ref;m)=cosh(md_t)/cosh(md_ref)`，且
`∂_m log ratio=d_t*tanh(md_t)-d_ref*tanh(md_ref)`；因为 `d -> d*tanh(md)` 单调递增，导数符号由 `d_t-d_ref` 决定。故共同质量区间可在各时刻按这个方向取端点外包，并用同一个 `m` 成员同时生成四时盒。若振幅、`C/A`、协方差、mask、训练或拟合选择随 `m` 改变，则必须随同一成员联合外包，q-only reducer 不适用；否则弃权。GOF 和窗口稳定性不替代联合 target coverage。

**D06 主比较与阈值**：三臂是 trainable-W、同预算 SLSQP、degree-4 Chebyshev 强基线；主要比较固定为 `rho=R_comparator/R_W`，两项都须有同源配对 `rho` 区间 hull 下界严格大于 `r_star=10/9`。沿用 `family_size=2`、单侧 `alpha=0.025`、主块长 `L=5`、`L=2,10` 敏感度、每条 10,000 次 paired block-bootstrap 和现有 `ABSTAIN_RATIO_UNDEFINED` 零分母规则。只有在事前建立新版本合同、并且主张仅为“两个 comparator 均跨过 10/9 的 decision-only IUT”时，才可另用 IUT 的联合错误控制；不得用它伪装各自风险比区间或静默覆盖 v1 的 Bonferroni 报告。

预算按一个 paired RunSpec/arm 计算，硬上限仍为 160 次 objective/gradient callbacks；setup、training、solve、selection 与 failure-recovery 全计，有限差分每次 probe 计 objective callback，native `nfev/njev` 必须与完整 event ledger 对账。故历史 toy global SLSQP `61` 个 objective probes + `12` 个 gradient evaluations 应报告为 `73/160`，不是 `61/160`；local `66+66=132/160` 是另一条已对账的 CPU fixture。它们只校准预算记账，不是 production RunSpec receipt。

**D06 数值依赖的较短闭合路线**：既然 bounded block-risk 是已选 estimand，固定有限 held-out panel 的风险门只需 source-bound、确定性向外的实际值误差盒：同一 immutable source 上对每个 planned arm/block/time 产生使用中的 `C,A,f0` 区间（以及用于该量的所有 RHS/solver outputs），完整传播 `q=C/(A f0)` 到 clipped score interval，再进入现有 paired risk reducer。必须保证该盒对整个已冻结的 D04 `f0` confidence-set union 有效；若 box 随参考改变训练/振幅/mask，改走完整联合外包。任何分母区间碰零、未覆盖的 block/time、source/hash 错配或未记数的失败都整项 `ABSTAIN` 并保留 planned 分母；明确 solver failure 才按合同记最大 bounded loss。这样可以认证实际有限 panel 的 risk inputs，**不必先证明 D11 对任意数学 RHS 的 uniform operator error**。后者仍是独立的算法级声明。若需从线性求解器残差得到 contraction/correlator box，应给 `||M^{-1}||` 或等价条件数上界，并对双线性量显式传播 `|B(x,y)-B(xhat,yhat)|<=||B|| (||yhat|| e_x+||xhat|| e_y+e_x e_y)`；单次 residual 标量不能直接变成风险单位误差。

风险浓缩必须沿用现有 iid macroblock 路径的真实独立性 receipt，或切到 D06 dependency-graph 路径并提供有来源的 graph validity 与色类 joint-independence 证据；reader 的结构哈希通过和 synthetic `kappa` 敏感性不估计真实依赖。不能证明任一输入律时，只保留数值 score boxes，不计算确认性 LCB。

**D11 degree-4 strong operator contract**：采用 `H=sum_i(T_i+T_i†−2I)`、三维 periodic spatial hopping、等权 unitary 3×3 links，`spec(H)⊂[-12,0]`、`Y=I+H/12∈[0,1]`。算符为 `G² P4(Y) G²`，`G=I+0.10 sum_i(T_i+T_i†)`；`P4(y)=sum_i b_i C(4,i)y^i(1-y)^(4-i)` 且 `0<=b0<=b1<=b2<=b3<=b4=1`。四个自由 controls 可用共同 fit IDs 优化，之后冻结；所有臂共用外层 sandwich、精度和 fit/eval IDs，control fitting、五次 Clenshaw matvec 与训练成本计入该臂。不得把该 strong baseline 写成未优化手工系数，也不得 post-fit clipping。有限 panel D06 可用上一段的逐样本 outward score boxes；若主张 `P4` 对任意输入都满足算符/舍入误差界，则仍须提交完整 stage residual、link/source 和 runtime arithmetic 证明，现有 `runtime_uniform_receipt=false` 不可提升。D11 默认域明确为**恰好单位二范数的有限 RHS**，其分量可以为零或次正规；whole-zero RHS 不在此域，若扩成 `||rhs||_2<=1` 或全体有限向量，必须另写输入域、零路径/缩放逻辑、动态范围及 dispatch 覆盖，不可从单位球面证明静默外推。若系数合同采用 canonical unitary links，另给 canonical-to-stored link 的误差传播；若目标直接定义在存储 bits 上，则谱区间证明必须覆盖这些确切 links。

依赖 receipt 选择也不再留模糊字眼：连续状态 pseudo-gap 单轨估计只能在实际 transition kernel 满足唯一平稳分布、每步 Lebesgue 绝对连续、Lipschitz density 以及某多步密度统一正下界等假设时使用；若生产 Metropolis/HMC chain 有正拒绝概率并停在原状态，则它有 atom，不满足每步绝对连续假设。改用经实际 updater 证明的 minorization/contraction、source-bound dependency graph 且每个色类 joint-independent，或 truly independent full-run units；保存间距、ESS、删去重复状态和 synthetic `gamma` 均不算证明。参考：[Karagulyan, Kasprzak & Alquier, arXiv:2610.20007v2](https://arxiv.org/abs/2610.20007v2)。

文字流程：`candidate-blind E reference -> frozen conditional target / covered F0 union -> three paired arms with all costs charged -> actual C/A/f0 outward boxes -> score intervals -> rho hulls at L=2/5/10 -> both strict lower bounds >10/9 -> otherwise ABSTAIN`；独立 D11 路线为 `fixed H/Y/P4/G²PG² contract -> either finite-panel score boxes or all-RHS stage residual proof -> no extrapolation between evidence classes`。

**下一执行者工作包：**不再扩充同族 synthetic optimizer 或 RHS panel。producer 先交付同一 source 的 E-reference arrays/IDs 与六门 receipts、freeze 的 fit/eval manifests、三臂 RunSpec 及对账成本、真实依赖/coverage ledger，然后只生成实际 panel 的 `C/A/f0 -> q -> score` outward boxes 和 full denominator 图文。D11 producer 若无 all-RHS 算术合同，只需把 finite-panel 数值 receipt 标成局部，不得声称统一算符证明。所有 production source、GPU/QUDA 和 independent review gate 未通过前继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。


### 2026-12-04 D06 failure-row 接口与 D11 /12 primitive 精化

**D06 failure-row 接口。** `source_reader.py` 可校验提交的矩阵 ID、shape 与 route，但不会核验 RunSpec 的完整计划左连接或 solver event 的真实性。数值 helper 已改为：完整臂走有限 C/A/f0 与 nominal q 外包；调用方掩码标记的失败臂可缺失这些值，helper 只在内存副本放临时占位以满足稠密数组 API，随后将对应 q interval 设为缺失标记，exact-fraction 行置空，并保留失败 score `[1,1]`。因此临时 `q=1` 不得用于分析或报告，nested derivation hash 只覆盖送入 ratio helper 的 sanitized scratch arrays，顶层摘要才覆盖调用方原始 arrays 与失败掩码；两者都不是 source-root/owner receipt。source-bound planned-key join 仍须先核实 (snapshot, split, block_id, arm)，再将 COMPLETE 与 AUTHENTICATED_SOLVER_FAILURE 分流，并通过 score_interval_rows 汇总。匹配失败记录且 q 缺失时，失败臂仍在 planned 分母；无匹配凭据的缺量整项 ABSTAIN。全臂预算失败只有在预注册规则明确其影响所有 planned keys 时才可逐键映射，不能从 run-level status 推断孤立 block 失败。以后 producer reader 接入时保留两个分支边界回归；它们验证 source join，不替代对上游事件的外部真实性审阅。

**D11 /12 primitive。** 当前 NumPy complex128 / 12. 的单分量控制用 x=0x1.c230e4c91c231p-4 得到 0x1.2c20988612c20p-7，精确 x/12 最近舍入为 0x1.2c20988612c21p-7，误差为约 1.137295 u |x/12|，因此不能再将该 complex-array division 描述成单次 u 误差。一个可审计的替代 primitive 是对实、虚分量分别执行 RN(r*t)，其中 u=2^-53、eta=2^-1075、r=0x1.5555555555555p-4=(1-u/2)/12。在 binary64 round-to-nearest、正确舍入标量乘法、渐进下溢且不溢出的前提下，
|RN(r*t)-t/12| <= (3u/2-u^2/2)|t/12| + eta。
若有 n_c 个 complex entries，逐分量绝对项的二范数可取 eta*sqrt(2*n_c)；全链仍须按实际向量布局和 stage operator ledger 传播。该式只闭合 /12 的局部 primitive；若不替换或绑定当前 NumPy dispatch，仍沿用条件性的 2u+2eta 预算并保持 runtime_uniform_receipt=false。即便替换，点积/reduction/FMA、link 存储误差、stencil 累加、Bernstein/Clenshaw、G sandwich、编译与 FTZ/DAZ、无溢出输入域仍需同一执行路径的合同和收据；不得据此宣称任意硬件或所有 binary64 向量均已覆盖。

文字流：完整 planned keys -> authenticated success/failure branch -> COMPLETE operands -> q/score enclosure; AUTHENTICATED_FAILURE -> [1,1]; unauthenticated missing -> ABSTAIN；/12 native-complex control -> componentwise primitive and exact coefficient identity -> local bound -> stage-by-stage arithmetic contract -> dispatch receipt or ABSTAIN_RUNTIME_CONTRACT。

本节没有新增测试、合成 RHS 或数值面板。代码接口审阅确认现有 score_interval_rows 支持按 planned (block,arm) 恰好一行并验证 failed row 必须精确 [1,1]；测试只在未来实现 source-bound wrapper 时保留两个上述分支负控，不新增重复的随机压力循环。D04/D06/D11 仍需真实 E-reference、paired source/coverage 与 runtime receipt，故维持 NOT_READY/UNCERTIFIED、physical_score=null，sealed data closed。

### 2026-12-04 D06 数值入口的失败臂缺失值与 provenance

仅补齐了可在本机闭合的数值边界：[`d06_numeric_error_bound.py`](d06_numeric_error_bound.py) 现在允许 `C/A/f0/q` 只在调用方标记的失败臂缺失或非有限；这些格点不进入比值运算，直接经既有失败规则给精确 score `[1,1]`，仍计入 planned arm-block 分母。完整臂继续要求有限外包盒、正 `A/f0` 分母和包含观测 `q` 的 outward interval。入口对原始 arrays、dtype、shape 与失败掩码生成稳定字节摘要，并记下 Fraction 比值/clip 映射及 outward binary64 转换；若完整臂分母盒不能保持正值，返回弃权，同时保留原始摘要、失败数以及完整臂弃权数。

本地函数只消费声明的失败掩码，输出 `failure_mask_authenticated=false`；摘要只能固定所读字节，不能证明 solver event 的真实性、planned-key 匹配、来源 owner、paired block IDs 或覆盖收据。当前分母守恒写作 `planned = failed_score_overrides + abstained`（全局分母弃权时）或 `planned = valid`（全部 q boxes 可传播时）；未知缺失仍不得伪装成失败。图文诊断可用下列最小文本流：`immutable RunSpec + planned IDs -> authenticated event join -> COMPLETE C/A/f0 boxes -> q=C/(Af0) -> exact clipped-score intervals -> paired risks`；另一支为 `authenticated solver failure -> missing operands masked only for arithmetic -> exact [1,1] -> same planned denominator`；缺认证事件则 `ABSTAIN`。

已有 D11 理论合同也已把固定形状/精度、admissible RHS、零与次正规输入、逐 stage 的相对加绝对误差、共享 DAG 父节点传播和不溢出域写清；`/12` callback 的局部反例及可替代 primitive 已注明。它仍是**条件算法合同**，不是当前 NumPy/BLAS 或 GPU dispatch 的运行时证明。D06/C/A/f0 的原始生产盒、source/event reader、paired block ID join、依赖/coverage receipt，以及 D11 对实际编译 DAG/FMA/reduction/FTZ/DAZ 的 producer receipt 和独立复核均未交付。故本地变更只关闭“已认证失败臂可带缺失 operands 进入数值传播”的实现缺口，不能升级 D04/D06/D11 状态；保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。未增加测试函数或合成报告；PR 精简时另删除两个仅检查风险/基线展示报告的重复 smoke tests，数值与合同回归保留。


### 2026-12-04 理论合同补遗与轻量接线边界

**撤回未绑定来源的临时 adapter。** 上一版 `build_failure_aware_score_interval_rows` 仅比较调用方传入的 planned/result 键和事件哈希，不能认证这些字节、solver 事件或签发者；它会多造一层容易被误读为 source-bound 的接口。现已删除该 helper 及其两条专属测试。保留既有 `bound_bounded_score_roundoff` 失败掩码和 `bounded_block_risk` score-row 入口：来源验证完成的 producer 才能把认证 solver failure 映射成精确 `[1,1]` 行。测试文件中已有的 failure-mask 精确端点检查仍保留。以后只有在不可变 snapshot reader 真正消费 source/event receipt 后，才补最少两条边界回归：匹配失败且无 operands -> `[1,1]` 并留在分母；无匹配失败且 operands 缺失 -> 整项 `ABSTAIN`。

**source-bound 生产输入合同。** 采用两阶段绑定以避免事前 root 预含未来 solver outputs：运行前由 owner/reviewer pin `preflight root`，覆盖 E-reference、唯一三臂 RunSpec、训练/评估清单、完整 planned block IDs、输入源摘要和执行规则；运行后 producer 写入 RHS/solver outputs、失败事件、`C/A/f0` 区间及 coverage receipt，形成引用 preflight digest 的 immutable result root。owner 在结果冻结后 pin final root，独立 reviewer 收到该 digest 并重放；reader 不要求在运行前知道 final root。planned key 为 `(preflight_root_sha256, split, block_id, arm)`；三臂共享有序 block IDs、时间 `(2,3,4,5)`、单位、归一化和 fit/eval role。每条 COMPLETE 行附四时的 signed `C` 与正值 `A,f0` 向外端点、nominal `q`、operand/source/solver digests、enclosure 算法/版本、dtype/runtime/舍入方向、随机覆盖事件或 deterministic proof ID。失败行必须匹配同一 RunSpec、arm、planned key 和可审 solver-event receipt；整臂预算失败只有在预注册规则写清受影响 planned keys 时才逐键映射。缺失、重复、意外键或来源不匹配整项 abstain；逐臂输出 planned/complete/failed/missing/paired 分母以及 objective/gradient/FD/setup/training/retry/recovery 对账，统一预算不超过 160 callbacks。SHA 相等只证明所读字节与被 pin 的摘要相同，不能替代来源授权或失败事件真实性。

为避免散列自引用，preflight manifest 只列运行前冻结的角色、路径和内容摘要；post-run manifest 只列结果子文件角色、路径和内容摘要，不把各自的 manifest 自身纳入其内容列表。reader 重算两阶段根摘要，并在 joined table 派生完整 planned key。对每个 operand 记录原始数组名、索引/轴序、字节表示（包括端序）、单位与端点的精确可解析表示（binary64 bits 或有理数）。保留从这些源字节到上下端点的推导输入，例如求解残差及其到解误差的界、归约顺序及舍入外界、振幅拟合和参考谱的允许域；生成脚本摘要须能定位相应版本。reviewer 据此在同一约定下重算并核对交付盒覆盖所得外界。画宽盒包含 nominal q 只保证包含观测点；若重放暴露错轴、错参考、未覆盖的拟合分支或未经约束的算术误差，即使 nominal q 在盒内也弃权。

**区间传播。** 对正的 `A_L,f0_L` 与 signed `C` 完整区间除法，并把 source nominal `q` 并入 `I=[l,u]`。单时刻 clipped loss `ell(q)=min((q-1)^2,1)` 的外包为 `[min_{q∈I} ell(q), max_{q∈I} ell(q)]`：下界在 `1∈I` 时为 0，否则取距 1 最近端点的平方并截于 1；上界若 `l≤0` 或 `u≥2` 则为 1，否则取两端较大平方。对四个冻结时间求均值得到 block-score interval。确定性外包不消费 alpha；随机 operand/f0 coverage 事件进入 `alpha_box`，并与 path/dependence 和三项 bounded-risk 下界共享总 `.05` ledger。

**依赖与覆盖 receipt。** 每个实际 joint score vector 绑定 ordered paired block IDs、完整失败掩码、target kind、dependency edge/proof 或真实独立 cluster 说明、色类 joint-independence 依据（若用 dependency graph）、initial/path TV 和 coverage event/alpha。reader 的 graph 哈希、合成 `kappa` 或 iid 假设本身不证明生产依赖。任何 box coverage、path transfer 或依赖定理没有 source-backed receipt，诊断必须给出 full planned denominator 并 abstain。

**bounded-risk Hoeffding 的三项预算。** [现有 reader](bounded_block_risk.py) 固定总预算 `1/20`、每项 `1/60`，使用 `log(60)<5` 的有理向外半径。沿用该 reader 作总体判定，须有对指定 estimand 的确定性全体 score 外包，且已证明实际抽样律满足独立块或依赖图定理，整个计划的路径转移无额外失覆盖开销。冻结 E 后算得的确定性外包只对应已声明的条件风险。

若 operand/共同 f0 的随机联合外包会失效，或以概率界将另一初始路径律转到目标路径律，则在观察结果前分配互不重复的预算份额 `alpha_box + alpha_path + a_W + a_SLSQP + a_Cheb <= .05`，三个 `a_j>0`；事件可相关，按 union bound 记账。纯确定性且有效的 enclosure、TV 上界本身不消费随机 alpha；但 finite-plan 目标中心相对 stationary target 的偏移须另用 `B_TV = n^-1 sum_i osc(f_i) delta_i` 等适用界直接扣减，不能改记为 `alpha_path`。对全部 n 个配对计划块，以三个精确变量 `X_W`、`X_SLSQP-(10/9)X_W`、`X_Cheb-(10/9)X_W` 分别构造下界。其支持宽度依次为 1、19/9、19/9。独立块的单侧 Hoeffding 半径为 `w_j sqrt(log(1/a_j)/(2n))`；有经证明的共同依赖图和有效着色时，根号内再乘色数上界。应向上包住半径，从外包允许的最小样本均值扣除统计半径及适用的 `B_TV`，三项下界都须严格大于零。认证 solver 失败按冻结规则赋值 1 并占原分母；失行或未认证事件整项弃权。该可变预算是待实现并复核的合同，现有接口没有这些参数。需要扣减随机失覆盖预算却只有固定 reader 时，总体决定为 `ABSTAIN`，可另报明确前提的诊断。

**共同 `f0` 不得逐行择优。** D04 的 `F0` union member 是全三臂、全 paired blocks 共用的 nuisance reference。对每个可行质量/参考 member，须用同一个 member 计算该 member 下所有臂和 block 的 `C/A/f0` 区间、配对 contrast 与风险界；最后对共同 member 取联合最坏值。禁止每行或每个臂各选一个最有利的 `f0` member。现有逐 block 取 `inf_{f0}` 的 reducer 是合法但更保守的松弛（`sum_b inf_m d_b(m) <= inf_m sum_b d_b(m)`）；若采用它，须保留其保守性并报告更宽的下界。只有在固定 E-reference 条件 estimand 下成立的围盒不可外推为 population ground-state claim；若训练/拟合让 `A,C`、协方差权重、mask 或 selection 随 `f0` 改变，须把这些量也纳入 joint enclosure，否则弃权。

**训练与选择的共享随机性。** 固定训练器、SLSQP 起点、degree-4 controls、fit/eval 分割和比较臂选择均要绑定到同一 RunSpec。若 risk claim 条件于已冻结训练/选择结果，receipt 明确写 `conditional_on_training_selection` 和对应 target；若要作无条件声明，coverage/IUT 必须包含这些共享随机变量，或给出在实际复用训练数据下几乎处处有效的条件 size。仅有固定外部训练器下的误差条、同一个 root hash 或 held-out 标签本身都不证明条件有效性。

**D11 任意 RHS 的算术合同。** 有限 panel 的逐样本 `C/A/f0` score box 与 all-RHS 算符主张是两种证据。all-RHS receipt 除绑定实际编译/dispatch/DAG、dtype、系数 bits、FMA、reduction order、rounding、渐进下溢/FTZ/DAZ 和 link provenance 外，须界定每个输入及每个中间值的范数/动态范围，并证明所有 primitive 不溢出。用混合误差写每段
`||fl(S_j(v))-S_j^can(v)|| <= e_rel,j ||v|| + e_abs,j`，其中该局部界的 `v` 是实际送入 runtime primitive 的向量；对线性节点令 `E_j=||vhat_j-v_j||`（`vhat_j` 为 runtime 输入、`v_j` 为 canonical 输入），则 `E_{j+1} <= ||S_j^can|| E_j + e_rel,j ||vhat_j|| + e_abs,j` 沿 DAG 向上传播；producer 必须外包 `||vhat_j||`。纯相对界只有在给出正的输入范数下界或另证齐次误差传播时才可用于全域结论。次正规数和 cancellation 项不能隐藏进纯相对误差。learned smear 与 degree-4 Chebyshev 各绑定自己的实际 DAG；任一节点未覆盖即 `ABSTAIN_RUNTIME_CONTRACT`。`/12` 的局部 primitive 界不能单独升级为统一算符收据。

这里的“任意 RHS”必须相对于**事前写定的 admissible input domain** 定义：至少给出格点/颜色/右端维度、范数、分量范围、允许的零与次正规输入、运行时缩放方式及输出可表示范围。本任务默认的统一算符声明域是固定 RunSpec 形状和 dtype 下所有 `||rhs||₂=1` 的有限输入方向，包含带零/次正规分量的向量；每种 dispatch/dtype 分别证明。推广到任意振幅还须证明实际缩放/重标度和最终输出舍入，并为溢出明确给出有证明的拒绝状态。固定指数范围的浮点运行不能对无界振幅作有限输出保证；已有 dynamic-range 诊断也见到极大输入产生非有限输出、最小 subnormal 输入丢失相对精度，因此不能把“所有 binary64 值”默认当成已覆盖域。域外输入须 fail-closed，不得从有限 RHS panel 外推 all-RHS 结论。

对多父节点（例如 P 的四分支累加），把上式中的单输入项替换为各条入边的传播：若精确节点 `z_j=sum_i L_ji z_i`，其本次调用在实际输入上的局部绝对误差上界为 `b_j`，则 `E_j <= b_j + sum_i ||L_ji|| E_i`。共享父节点只生成一次本地误差记录，其影响须沿每条实际使用的边传播；若实现重新计算了该节点，则分别记录每次调用。固定 controls 下可按线性算符范数传播。若声明也覆盖由 links 生成 controls 的过程，须另行外包 controls 与后续乘法（例如误差项 `||Dhat-D|| ||vhat||`），并追溯到其实际生成路径。最终 receipt 应给出可重算的 `E_root <= alpha ||rhs|| + beta` 或更紧的有效外界、范数定义和适用域；单一 RHS 的残差无法确定这两个常数。[现有完整算术诊断](local_learned_smear_total_roundoff_20261203_v1/README.md)

文字流程：`immutable source/event receipt -> exact planned denominator -> verified success boxes / verified failures [1,1] / unknown missing ABSTAIN -> common-f0 memberwise paired risks -> dependence/coverage alpha ledger -> two comparator gates`；D11 另走 `actual dispatch DAG -> per-stage mixed relative/absolute error + intermediate range -> outward propagated bound -> uniform receipt or ABSTAIN`。本补遗不新增测试、合成面板或生产数据；被删的 adapter 没有 source-bound 行为，删除不改变已有 risk reducer。当前可见 source 与 runtime receipts 仍不足，D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

**2026-12-04 测试精简。** 删除 `test_optimize_d06_bootstrap_coverage.py`、`test_optimize_d06_hac_coverage.py`、`test_optimize_d06_hac_grid_coverage.py`：三者只回归已判定欠覆盖、未接入验收门的 percentile/HAC 诊断生成器。保留对应源码、图文与历史结果作可审计记录；保留当前 bounded-risk、配对分母、failure、coverage reader 和 α 账本回归。没有运行测试；删除这些诊断测试不改变对欠覆盖方法的历史结论，也不构成 D06 覆盖证据。


### 2026-12-04 Astra 输入收敛：同源 operand enclosure 与 D11 runtime arithmetic

**D06 的可复核数值起点。** `C/A/f0` 外包盒必须由同一 immutable result root、同一个 RHS/block、同一时间索引与拟合分支生成；把对应 `block_id × arm` 左连到冻结的 paired planned IDs，任何缺行、重复键或无 solver-event 的失败都保留在完整失败分母并使该 arm/比较弃权。原始 solver 证据至少绑定矩阵/右端/解的字节、算子及预条件器、范数、停止准则、舍入环境与 residual outward bound，不能把 solver 的终止标志当作解误差界。

可用 source-bound 预条件残差把解误差接入 correlator：若对实际矩阵 `M` 和预条件器 `P` 证明 `||I-PM||_2<=eta<1`，且 `r=b-M*xhat` 有向外上界，则

```text
||x-xhat||_2 <= ||P r||_2/(1-eta).
```

这比要求全配置族的 `sigma_min(M)` 统一正下界更可执行；`eta`、`||Pr||`、`M/P/b/xhat` 必须来自同一配置与 source root。对实际双线性收缩 `x† Γ y`，将两侧误差界 `eps_x,eps_y` 传播为 `||Γ||_2 [eps_x||yhat||_2 + ||xhat||_2 eps_y + eps_x eps_y]`，再加复数归约和 correlator 归一化的向外舍入项。`A` 的拟合与共同 `f0` nuisance set 也要在同一 block/coverage event 下联合外包；不允许跨不同 source 拼点值或逐 arm 选有利 `f0`。这是 producer provenance 合同，不是当前 synthetic suite 已提供的真实盒。

**D11 runtime 算术合同的可执行域。** 把“任意 RHS”解释为冻结 RunSpec 形状、dtype 与算子 DAG 下的统一方向界；先提供一个 CPU 参考执行路径：binary64 输入按其精确 dyadic 分量读入，只有当 `sum(Fraction(Re(v_i))^2+Fraction(Im(v_i))^2)==1` 才属于默认 exact-unit domain。普通浮点 `normalize(v)` 的结果通常不满足这个精确等式，因此不得静默归入该域。若实际方向 `u` 经编码得到 `v` 且有证明 `||v-u||_2<=delta`，则把 admissible input 改成完整外壳 `||v|| in [1-delta,1+delta]`，并在输出界额外加 `||O_can||_2*delta`；没有 source-bound `delta` 就不能声称覆盖任意单位方向。

CPU 参考对冻结 DAG、link 与系数的约定精确有理表示全程执行，只在最后对 `d` 个复分量的实/虚输出各作一次 round-to-nearest binary64；在无溢出、未改变 rounding mode 的条件下，目标界为

```text
||y_float - O_can v||_2 <= u ||O_can||_2 ||v||_2 + sqrt(2d)*2^-1075,
 u=2^-53.
```

生产交付须向外证明 `||O_can||_2`、精确系数/link 与 canonical 算子的对应关系，并明确次正规数处理、非有限输出拒绝及参考路径成本；若输入 link/系数只是近似存储，另加其算子扰动界。此 CPU reference 只是一种可重放统一合同，不认证现有 NumPy/GPU/QUDA dispatch，也不替代 D06 实测 bounded block-risk。

**图文诊断和剩余输入。** `immutable preflight root -> same-source RHS/M/solver event -> residual/preconditioner enclosure -> C/A/f0 boxes -> paired arms + complete failure denominator -> dependency/coverage and alpha ledger -> bounded block-risk`; `exact dyadic unit RHS -> exact-rational CPU DAG -> final binary64 rounding + underflow allowance -> all-direction bound or ABSTAIN_RUNTIME_CONTRACT`。当前 checkout 仍无 production E-reference、同源三臂 `C/A/f0`、有效 paired-block receipts 或设备算术 receipt；下一执行者只接入一次已授权 immutable package 并按上式重放。理论条款补齐不改变 `NOT_READY/UNCERTIFIED`、`physical_score=null` 或 sealed-data 状态。
</details>

### 2026-12-04 D06 alpha 与 finite-plan TV reader 接缝

将此前标记“待实现”的可变 union-bound 预算接入 [`bounded_block_risk.py`](bounded_block_risk.py) 的 exact interval-Hoeffding reader。可选 `alpha_ledger` schema 要求 `alpha_box`、`alpha_path` 和恰好三项 `alpha_events`（`trainable_w`、`same_budget_slsqp`、`degree4_chebyshev`）；概率均以 `Fraction`/精确 decimal-string 读入，并拒绝总额超过 `1/20`。默认行为保持每项 `1/60` 及原有 `log(60)<5` 包络。非均匀预算使用 `x=2^k z, 1<=z<2` 的范围缩减和 `log(x)=2 atanh((x-1)/(x+1))` 正项级数，以几何尾项给出有理 `log(1/alpha_j)` 上界，再以整数平方根外包各臂半径；返回值逐项保留 alpha、log 上界和 radius。外部 `alpha_box/alpha_path` 只登记预算，reader 不认证对应 coverage/path-transfer receipt；结果仍 `certified=false`、`physical_score=null`。

增加 `initial_tv_bounds_by_block` 可选输入，要求每个计划 block 一个精确 `delta_i∈[0,1]`。对 finite-plan center 分别扣除 `B_TV,W = mean(delta_i)` 与 `B_TV,contrast = (19/9) mean(delta_i)`；它们与 `alpha_path` 的概率账分开输出。缺少 TV 向量时维持固定-target premise 并明确标记 `NOT_SUPPLIED_FIXED_TARGET_PREMISE`；传入数值也仅记为 `CALLER_SUPPLIED_UNAUTHENTICATED`，不会冒充源证明。输入 TV 有独立 digest，reader 同时输出未修正中心、偏差界、修正中心和扣偏差后的 LCB。

文字诊断：`冻结总 alpha=0.05 -> 留出 score-box/path-transfer 预算 -> 三个配对事件各自分配 alpha -> 有理 log 与 sqrt 向外包络 -> 单列 path-event coverage 与 finite-plan B_TV -> 扣减 W denominator 和 SLSQP/Cheb 两个 contrast -> array-only 通过或 abstain`。更新的是 bounded-block-risk 统计 helper，不是 Markov/block-law、同源 `C/A/f0` boxes、paired IDs、solver residual provenance 或 source coverage 的生产 receipt；这些输入及完整失败分母仍未到位。

原有 `tests/test_optimize_d06_bounded_block_risk.py` 内加入非均匀 alpha、预算超限拒绝及 per-block TV 扣偏差检查（未新增测试文件）。该定向文件 **24 passed**，实现/测试 `py_compile` 与 `git diff --check` 通过；未运行全仓套件。Optimize 的 D04 reference、D06 三臂生产校准和 D11 实际 runtime DAG 收据仍未满足，因此任务状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 Kunshan 指定路径 source preflight

只读 SSH 到登记主机成功（远端 `hostname=login07`）。只检查现有 TODO 指定的生产/开发数据路径 `/data/jinchen/ensembles/S16T16`、`/data/jinchen/ensembles/S16T16D`、`/data/jinchen/ensembles/S16T16E`，以及登记项目目录 `/public/home/acwzoxdwvj/LatticeArena`；四者均不存在。没有遍历远端 home 或其他目录，因此这是有限路径负结果，不表示远端不存在任何数据。它和当前 checkout 未提供 immutable E-reference、三臂同源 `C/A/f0`、paired block IDs、solver residual/runtime receipts 的记录一致；不提交 GPU 作业，不读取 sealed split。

文字诊断：`registered host reachable -> 4 exact planned locations absent -> no authorized source root -> no operand enclosure or paired-risk replay -> D04/D06/D11 remain NOT_READY/UNCERTIFIED`。只有 source 按授权路径出现后才可执行既定 intake；`physical_score=null`、sealed inputs closed。

### 2026-12-04 Astra 理论合同交叉审阅

Astra 只读复核确认理论输入已足以交给 producer：D04 继续使用 candidate-blind E-reference；D06 必须由同一 immutable root 给出三臂同源 `C/A/f0` 盒、配对 planned block IDs、经认证的失败事件与完整分母，保留同预算 SLSQP 和 degree-4 Chebyshev 两个比较及 `r_star=10/9`。共享 nuisance `f0` 要对所有臂/block 用同一可行 member 联合传播。bounded block-risk 的 `alpha_ledger` 与 per-block finite-plan TV 接口已落在 reader 中，但输入 digest 不是 coverage/依赖证明。D11 all-RHS 声明须绑定 exact admissible domain、实际 dispatch/DAG、混合舍入与动态范围；CPU 有理参考只证明其合同，不代替实际运行路径。

本次不再增加 synthetic optimizer/RHS 扫描或测试。剩余 producer 包为 E/reference 与同源 solver operands、paired IDs/失败事件、依赖/coverage receipts、残差到 `C/A/f0` 外包的数值 provenance，以及实际执行端的 D11 arithmetic receipt；图文报告保留完整 planned/valid/failed/abstained 分母。以上条款是理论收敛，不是 production receipt，维持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-04 D11 runtime arithmetic receipt reader

新增 [`d11_runtime_arithmetic_contract.py`](d11_runtime_arithmetic_contract.py)：source-snapshot reader 在同一快照中验证 runtime receipt 与其声明的 review-receipt bytes，再要求逐项绑定 `learned_smear` 或 `degree4_chebyshev`、冻结 RHS shape/dtype、全 admissible domain 覆盖、CPU/GPU binary/kernel/compiler/runtime/architecture、rounding/FMA/reduction/division/FTZ/DAZ 与 underflow 处理。它用 `Fraction` 重算 ordered DAG 每节点 `E_j=b_j+sum_i ||L_ji||E_i`，检查所有节点都能到达输出、component 动态范围不超过 binary64 最大有限值，并拒绝 finite RHS panel、未绑定的 dispatch/DAG、非保守总界、缺失局部误差/范围 receipt。

回归并入现有 `test_optimize_d11_operator_contract_audit.py`，不新增测试文件。检查覆盖一个 source-byte-bound 的两节点有理 DAG，以及有限 panel 的拒绝；测试文件 `3 passed`。结果状态是 `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF`，明确仍不认证 binary、reviewer、local error proof 或 DAG 完整性；它是 producer receipt 的 source-snapshot consumer，还未接入生产 D11 candidate gate。文字流：`receipt bytes -> all-RHS domain and dispatch checks -> exact node-error/range propagation -> shell delta contribution -> conservative output enclosure or ABSTAIN`。

实际编译 receipt、每条 CPU/GPU dispatch 的真实 DAG、SU(3)/算子 source、逐节点局部舍入与范围证明及独立审阅仍未提供；有限 RHS 扫描不能代替统一界。此代码只补齐可审计 receipt 的读取和有理数重算，不关闭 D11 生产门，也不改变 D04/D06/D11 的 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 D11 接入 operator gate 与 D06/D04 数值 ID 边界复核

**已落地的 gate 行为。** `apply_optimize_d11_operator_gate` 现在要求并捕获 `runtime_arithmetic_receipt` 与独立 review bytes；生产 split 即使显式关闭一般 source-byte gate，也不能用 metadata-only 分支绕过 all-input runtime contract。runtime receipt 的 ordered DAG SHA-256 由 nodes/output/proof digest 重算后对照声明值；expected dispatch/DAG 摘要必须是非占位 SHA-256，不能以 `null` 关闭 pin。norm-shell 定义为编码 RHS 与目标精确单位向量的 L2 距离 `<=delta`。本轮发现并补上旧合同遗漏的算子桥：执行精确算子 `O_d` 必须等于有序 DAG digest，冻结目标算子 `O_c` 必须等于同一快照中的 operator-map digest；receipt 另给 `eta >= ||O_d-O_c||` 及 `||O_c||` 外界和 relation-proof bytes。reader 用精确有理数重算 `E_DAG + eta(1+delta) + ||O_c|| delta`。缺算子关系 proof、目标 hash 错配或报告总界低于该式时 fail-closed。返回 `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF`，只到 draft，不是实际 runtime proof。D04 raw IDs 的 uint64 范围检查先于 int64 转换；D06 score reader 用相邻元素判断 block ID 单调性，避免有符号 `diff` 溢出。

**D04/D06 下一次 production adapter 的最小数据流。** 先捕获单一 preflight root，分别保存事前冻结的 RunSpec 与不可变 execution ledger。连接键固定为 `(preflight_root, split, block_id, arm)`，每个 arm/time 是子键；完整输出逐行绑定配置/输入 digest、执行事件 ID、solver binary、残差及其到 solution/operator error 的外向界、允许拟合域、计算次序和 unit。对 COMPLETE 行，从同源原始字节位置重算 `C(t)`、`A(t)` 和共同 `f0(t)` 的外向盒，逐项报告 `A_L>0`、`f0_L>0`、有符号除法 `q=C/(Af0)` 外包与最终 clipped score 端点；不同臂、block 或时间不得拼独立点值。所有臂和 block 必须复用同一个 candidate-blind `reference_id + f0_box_member_id` 后再对成员取最坏风险。只有 source ledger 中同键、预注册失败码和可审阅 solver event 同时存在时才允许 failure score `[1,1]`；丢失/重复/错臂/无法认证失败均保留 unresolved 并弃权。先对计划表左连接结果，再输出三臂各自 `planned/complete/authenticated_failure/unresolved`、调用预算与全成本，包含同预算 SLSQP 和 degree-4 Chebyshev 对照。

数值 enclosure provenance 不能停在“盒已绑定哈希”：需列每个 operand endpoint 的原始 array/key/row/byte offset、端序和浮点 bits 或 exact rational、残差界来源、区间运算版本/舍入方向及独立 reviewer digest。coverage receipt 绑定 score matrix、dependency graph/真实伪谱隙、初始 TV 与失败补全规则；`alpha_box + alpha_path + sum(alpha_events)<=.05` 和 finite-plan `B_TV=N^-1 sum_i osc(Z_i) delta_i` 分列。随机路径的 TV 只作为同一联合事件的 probability cost；逐块边际 TV 只扣均值，不能移入 joint event alpha。两项已接受 estimand（bounded block-risk 与原 risk-ratio）分别给结果，不按任一 lane 的通过冒充另一 lane。

**D11 proof-byte 缺口（以下迭代已补 source-byte 结构绑定）。** 此前 runtime snapshot reader只核验 runtime receipt/review hashes，`coverage_proof_sha256`、`local_bound_receipt_sha256`、`range_receipt_sha256`、`reviewed_bound_receipt_sha256` 等未对应实际 bytes。现由 `runtime_arithmetic_proofs` bundle 捕获并校验这些 payload；review receipt 绑定去掉 review hash 后的 claim digest、proof bundle hash 和 source root。哈希/身份仍是声明，且 reader 不证明 proof 内数学论证有效，也不复核实际 device execution。CPU/GPU 两条 dispatch 各有自己的编译产物/配置/DAG；learned-smear 的证明不能替 degree-4 声明，反之亦然。

文字流程：`pinned D04 reference + D06 RunSpec -> same-root C/A/f0 operands and residual proof -> paired (block,arm,time) left join -> complete/failure/unresolved denominators -> numeric q/score intervals -> dependence/coverage + alpha + finite-plan TV -> compare trainable-W, SLSQP, degree-4`；`runtime receipt/review/proof bytes -> recompute dispatch+DAG hashes -> exact rational error/range replay -> all-input coverage or ABSTAIN`。本轮不生成 production package、不访问 sealed split、不跑 GPU/QUDA。五个定向文件（D11 audit/gate、D04 raw reader、D06 snapshot/numerical reader）**63 passed**；这些只验证结构、算术与 synthetic fixture，不是生产 receipt。当前 D04/D06/D11 均 `NOT_READY/UNCERTIFIED`、`physical_score=null`，此 TODO 保留。

### 2026-12-05 D11 proof-byte bundle 与非循环 review 绑定

runtime snapshot schema 增加 `runtime_arithmetic_proofs` source role。bundle 必须恰含与 RHS domain 对应的实际 coverage proof、（norm-shell route 才需要）direction-encoding proof、DAG proof、每个节点的 local-bound 与 range proof、canonical-to-executed operator relation proof、reviewed total-bound proof；payload 以 base64 bytes 编码，reader 按节点名和 claim hash 逐一核对 SHA，并拒绝缺失、额外或不匹配条目。runtime review JSON 由严格字段合同解析，绑定 `runtime_claim_sha256=H(receipt excluding review_receipt_sha256)`、proof bundle SHA、`link_manifest/operator_map/kernel_source/su3_receipt` root、不同的 source-owner/reviewer 声明、review scope、状态和决定，避免 review hash 自引用。

文字诊断：`one D11 snapshot -> parse runtime receipt + proof bundle + review JSON -> verify each child proof byte against its receipt digest -> recompute rational DAG error -> check non-cyclic claim and external source-root review binding -> RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF / ABSTAIN`。结果显式给出 proof-byte planned/valid 分母与 `review_identity_authenticated=false`。这证明被审 payload 的字节和引用关系匹配；不证明 proof 内容的定理前提成立、reviewer 身份真实或实际 CPU/GPU binary 执行与声明一致。仍需已授权、实际 dispatch-specific 编译/设备 receipt、各节点可信误差与范围证明和外部独立 review。

改动只扩展现有 `d11_runtime_arithmetic_contract.py`、D11 gate 和两份现有测试文件，没有新建测试文件。定向验证：`test_optimize_d11_operator_contract_audit.py` **3 passed**；`test_optimize_evidence_adapter.py -k d11` **4 passed**。合成 fixtures 仅检查结构、SHA 回链、非循环 review 和 tampered bundle 拒收。D04 同源 reference/fit、D06 三臂 `C/A/f0`、paired block/failure denominator、数值 provenance、依赖与覆盖 receipts，以及真实 D11 runtime proof 仍缺；所有 task 状态保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。

### 2026-12-05 D11 目标算子桥接与 runtime 总误差 v2

runtime receipt 已升级 v2，统一比较对象明确为冻结目标 `O_c u`。source-snapshot reader 复算两个 operator identity digest、ordered DAG error、operator-difference contribution 和输入方向贡献；proof bundle 新增 `operator_relation_b64`，review scope 也绑定这一桥接义务。测试复用原有两个 Optimize 测试文件：D11 有理 DAG / gate 定向命令 **6 passed**，并包含 `eta>0` 的准确传播和低报总界拒绝；`py_compile` 通过。未新建测试文件。

文字流：`pinned operator map O_c + runtime DAG O_d -> node-wise E_DAG -> eta(1+delta) + ||O_c||delta -> exact Fraction total -> proof/review-byte binding -> draft-only / ABSTAIN`。这让 reader 对声明的算术合同闭合；proof hash 仍不证明 proof 前提、device binary 忠实执行、任意输入域的范围或外部审阅身份。真实 dispatch proof、D04/D06 source operands、paired IDs、全失败分母、覆盖/依赖收据继续未认证。

### 2026-12-05 Optimize reader 合同复核补丁

D06 的 per-route `SourceByteSnapshot` 入口现在拒绝三个 route 来自不同 root 的 bundle，并在 source verification 中回报 `root_binding`；单一 `source_root + source_paths` 入口明确回报一个共同 root。D11 现在拒绝 exact-unit input domain 携带 norm-shell 专属 `delta_bound_exact`/方向 proof 字段。Norm-shell proof 改为结构化、严格 JSON：对长度 $d$ 的 complex128 向量，每个精确单位方向的 $2d$ 个实分量各做一次 RN-even binary64 转换且 gradual underflow 时，
\[
\|\hat v-v\|_2\le 2^{-53}+\lceil\sqrt{2d}\rceil 2^{-1075}.
\]
helper 以整数平方根和 `Fraction` 生成精确有理数，reader 绑定并重算 shape/dtype/formula/rounding/underflow 后才接受相等的 delta。推导只覆盖“exact dyadic unit vector -> 一次直接分量转换”；float normalization、投影、field header/layout 映射和实际 binary 是否遵守该 primitive 仍需独立证明。现有 Optimize 测试文件复用既有测试函数：两份定向文件 **38 passed**。文字流：`three route snapshots -> canonical root equality -> source hash gate`；`exact unit vector -> componentwise cast bound from dimension -> direction proof bytes -> DAG/operator bridge -> draft-only or abstain`。source root 与 SHA 相同只表明 package/bytes 的内部指向一致，不能代替来源 authority、真实 paired production data 或 reviewer 身份。当前 D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 待执行的 D06 联合外包和 D11 节点证明复算

**D11 软件合同与生产证明分开计。** [`d11_runtime_arithmetic_contract.py`](d11_runtime_arithmetic_contract.py) 的 v3 `all_finite_encoded_rhs` 仍解析输入范数和有理误差项，但因未声明可重放的超范围输出表示，现在一律 `ABSTAIN_RUNTIME_CONTRACT`；现有未缩放 G 的首阶段溢出反例排除其普通 binary64 全幅声明。v2 exact-unit/norm-shell reader 保留。第三个未勾选项代表 producer 提交实际 dispatch/node range/error proof、field/header 布局映射并经独立 reviewer 核验；reader 的有理算术重放不会认证这些前提。后续不再增加同族 synthetic contract 或 report-hash 测试。文字流程：`v3 full-range receipt -> output representability check -> current binary64 path abstains; v2 bounded domain -> actual dispatch proof + independent review -> conditional uniform claim or ABSTAIN`。

- [ ] **PRODUCTION_INPUT_REQUIRED** 由同一 immutable source root 捕获的生产 reference、RunSpec、原始 operand、C/A/f0 区间、solver-event 与 numeric-enclosure provenance 重建三臂全计划表。逐个 paired block ID 核对三臂均来自相同预注册单位/时间窗；按 ID 显式连接，不得按数组行序配对、删除缺臂 ID 或以成功行重命名。逐行核对 planned = complete + authenticated_failure + unresolved，完整列出各 arm 的 planned/valid/failed/abstained。重算 C/A/f0、残差到 contraction 的放大界、拟合分支和舍入外包。对共同 f0 可行集合 S 的每个覆盖子域 D 和每个计划 block i，保留原有 score 外端点 l(i,j,D)、u(i,j,D)。对照 j 的样本中心下界为 min_D mean_i[l(i,j,D)−(10/9)u(i,W,D)]，W 分母下界为 min_D mean_i l(i,W,D)。这个次序允许对同一 D 的区间作保守解耦，且保证一个共同 nuisance 落入至少一个覆盖子域。不得只取最优子域或把各 block 的最佳拟合成员拼成一个 reference。未覆盖 S 或存在 unresolved 行即弃权。两项比较分别列结果。
- [ ] **PRODUCTION_INPUT_REQUIRED** 由 producer 绑定 block 选择及适用于**实际**三臂分数的依赖定理。对随机共同 reference 可在已证条件抽样律下应用集中界，或先为固定真实 reference 证明边际事件，再以同时覆盖的 score 盒确定性下包该事件所需样本中心。第二条仅支持预先固定的真实 reference，不能用逐点 size 声称全族同时覆盖。输出各项置信半径、路径失覆盖与 finite-plan 偏差并逐项重算门槛。
- [ ] **PRODUCTION_INPUT_REQUIRED** D11 v7 每个节点随 proof bytes 提供 mantissa-space 的全域局部误差 ε、父边增益 L 和覆盖精确/扰动输入的范围。独立复核员验证每个合规节点的舍入误差 ≤ ε 及父边扰动和界；有理 replay 重算 e(v)=ε(v)+Σ L(v,p)e(p)。乘法节点可用 |ab−a′b′| ≤ |b|·|a−a′|+|a′|·|b−b′|，范围必须覆盖扰动值；重复 operand 合并为同一父边。对每个实际 dispatch，producer 绑定 all-finite encoded RHS 的 source field/header shape、ordered axes、byte strides、endianness、dtype、complex packing 与 layout digest，证明共享指数输入缩放保留输入 signed-zero 位、L2 enclosure 对 `+0/-0` 等价、mantissa/exponent 输出 ABI 与输出零符号规则，并列出编译器重关联/FMA、归约顺序、overflow/underflow、FTZ/DAZ、次正规数及可达分支；顺序可变时覆盖所有允许顺序。runtime receipt 的 `rhs_layout_sha256` 必须等于该 snapshot 捕获的完整 layout digest。该全域合同不再要求 RHS 是 exact unit vector 或只经历一次 direct cast。DAG 外界还须并入 canonical operator 扰动预算。字节与有理递推可独立重放；节点界前提、binary 对 DAG 的忠实性及全输入覆盖仍需真实编译/设备记录和独立复核。

**D06 重放输出。** 每个计划 block 同列三臂；各臂列出事件、共同 reference member、所用时间、C/A/f0 区间、分母距零下界及 score 端点。给出残差到解误差、收缩、拟合、舍入四步各自的来源与外包；同键已认证 solver failure 记 [1,1]，未知缺量计 unresolved 并弃权。按 arm 与配对 block 各列一次分母；任一臂有认证失败的配对 block 仍参加两项比较。另一表列 SLSQP、degree-4 与 W 正分母的原始下界、各自统计半径、finite-plan TV 扣减、最终 LCB，另列 score-box/path 的失覆盖预算与实际依赖图或 kernel 证明。图可用三个 LCB 对零的误差条，缺包则用上述列头及弃权原因。D06 只在三项均严格正且其余冻结门满足时支持条件风险判定；三项 LCB 本身只检验冻结门槛，风险比区间仍需相应的区间证据。

**D11 的 RHS 域须与计划算例逐项对应。** 当前 `link_manifest` 在 gate 中按字节取摘要，`research_contract_v1.json` 给定三维空间周期边界和三色平移，均未提供生产场的存储轴序、dtype 或批次语义。对每个计划 (case, dispatch)，从同次执行的 link/field header 与 RunSpec 独立读出空间尺寸、颜色和 spectator 轴、布局、复数表示、输入/输出 dtype、固定时片/边界，以及允许的单位 RHS 域。用 producer 提供的布局映射核对 runtime receipt 的 `input_domain.shape/dtype/scope` 与范数；复数拆实或自旋分块实现须证明还原后仍覆盖全部目标方向，并将误差换算到同一输出范数。文本逐行列出 case、dispatch、header/source digest、目标域、证明域及未覆盖的轴/方向。相同元素总数、任意正 shape 或测试 fixture 的尺寸都不能推出域相等。缺 header、域映射、计划中的 dispatch 或覆盖证明时，仅报告所声明域内的 DAG 有理重放，统一生产结论弃权。

**D11 统一误差的比较对象。** 对 shell 中编码输入 v、理想单位方向 u、执行 DAG 的精确算子 O_d 与目标 O_c，用同一输出范数记 E_DAG 为 shell 上实际 dispatch 相对于 O_d v 的统一绝对误差。若证明 $\|v-u\|\le\delta$ 及 $\|O_d-O_c\|\le\eta$，则三角不等式给出 $E_{\rm DAG}+\eta(1+\delta)+\|O_c\|\delta$；exact-unit 取 v=u、δ=0。η 只含尚未在 DAG 中计入的系数/link/算子近似。shell 半径本身不能推出给定方向的距离（反向单位向量也在 shell 内）。节点表列 dispatch、binary digest、RHS 域、节点数/已证明/失败/弃权、输出误差各项与其所对的精确算子，另列各计划 dispatch 的完整分母。不得用单位域上的绝对误差乘任意 RHS 模长外推到所有幅度；若声明含非单位输入，须新证实际缩放、极端幅度与 overflow/underflow。当前缺同源生产 operand/依赖收据和经过审阅的实际 binary 算术证明，D06、D11 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 Optimize 测试集精简

删除 `test_d11_refreshed_report_matches_current_sources_and_artifacts`：它要求有日期的历史报告永远与当前源码 hash 完全一致，和活动 D11 gate/算术合同无关，也会把源码更新误报为功能失败。删除 `test_optimize_d06_hac_fieller.py`：其 Fieller/HAC stress 在 TODO 已记录的 54 个 DGP cell 中未达到全网格 coverage 标准，属于未选中的历史替代方法；生成脚本、图文报告和结论保留。另从 Optimize 测试删去 9 个 PNG 字节数阈值；artifact SHA 已校验文件完整性，字节数不会额外证明图像内容。保留临时目录中的 `audit()`→`build()` 产物完整性测试、D11 rational DAG 成功/拒绝路径、source-byte tamper gate 及 D04/D06/Wilson 各自的输入边界测试。此次只移除非活动方法的重复测试和无信息断言，不将此精简解释为任何生产校准通过。

本轮又把 Gaussian-sandwich 与 matrix-free-Clenshaw 两份相同的 report-hash/no-clobber 测试合成一个参数化用例；两个 builder 的报告摘要、源码快照摘要、artifact hashes 和拒绝覆盖仍逐一检查。两个相关测试文件 **12 passed**；该改动净删 20 行重复测试。

### 2026-12-05 D11 全有限 RHS 的统一运行时合同候选

若“任意输入”指任意有限 IEEE-754 complex128 RHS（含零、次正规数和最大有限数），唯一可接受的全幅合同必须把输出表示一并定义。令每个输入分量按其存储 bits 精确解码为 dyadic rational；对固定 binary64 link/coefficient bits 定义的算子，`+,-,*,/` 可由整数有理数精确重放。生产实现可用规范化 `(mantissa, exponent)` 向量逐节点缩放：输入先用精确二次幂归一化，每个固定线性节点在有界 mantissa 上执行，记录 outward local error，再用整数 exponent 累加缩放；所有非有理 primitive 改用带证明的外向区间。零输入单独精确返回零。

统一声称需对全部有限输入证明
\[
\|\widehat{O}_{enc}x-O_{enc}x\|_2\le E_{DAG}\|x\|_2,
\qquad
\|O_{enc}x-O_cx\|_2\le \eta_{op}\|x\|_2,
\]
其中第二项是 encoded link/operator 到冻结 canonical operator 的桥；若字段布局使 RHS 也有相对误差 $\delta$，再显式加入输入映射项。总误差为 $(E_{DAG}+\eta_{op}+\|O_c\|\delta)\|x\|_2$，不能把单位向量上的常数误差直接乘幅度。

这给出一个理论上完整的生产路线，但会改变结果接口与成本，且当前没有对应 GPU dispatch 实现或逐节点 proof。已存在的 exact-rational 小格点 oracle 只验证已编码有限维算子的数学值，不是这个 runtime 收据。故现行可验收域仍是有来源的 exact-unit/norm-shell；全幅 schema 继续 `ABSTAIN_RUNTIME_CONTRACT`。若后续启用 scaled output，应把其 setup/solve/total 成本纳入同预算 SLSQP 与固定 degree-4 Chebyshev 比较，并在同一次 production snapshot 中给三臂同源 `C/A/f0`、配对 IDs、失败分母和依赖/coverage 收据。文字流：`finite RHS bits -> exact dyadic decode -> per-node scaled DAG + outward error -> scaled output -> canonical-operator bridge -> all-dispatch review / ABSTAIN`。

**D11 算术负例需要保留在合同中。** 本机 NumPy 2.5.1 可复现：`complex128` 的 `x=0x1.c230e4c91c231p-4` 经数组表达式 `x/12` 得 `0x1.2c20988612c20p-7`，而对精确 binary64 输入用 `Fraction(x)/12` 后单次 RN-even 得 `0x1.2c20988612c21p-7`。这是该环境中一次 `complex128 / 12` 与“理想实数运算后单次舍入”不等价的具体反例，不说明所有 NumPy 运算或生产 backend 都有相同偏差；它足以禁止把实际除法默认为一条正确舍入 primitive。D11 local-bound receipt 必须绑定真实除法/倒数乘法执行图和对应的已审阅局部界，并覆盖所有允许的 reduction/FMA/runtime 分支。复现只用 `float.hex()`、`Fraction` 和一元素 NumPy 数组；未增加重复测试。文字诊断：`source-level exact DAG -> actual primitive mismatch counterexample -> broaden/review local enclosure -> uniform all-RHS claim or ABSTAIN`；生产编译/设备与 GPU 执行仍未提供，D11 不升级认证。

### 2026-12-05 Astra 复核：有限 D06 面板与 D11 全域算符是两条证据链

对 D06，理论和实现目标已经足够确定，不需要再增加同族 synthetic optimizer：从同一 immutable root 取 D04 reference、RunSpec、三臂原始 operands 和每行 `C/A/f0` 外包；按冻结 ID 左连，不允许行序配对或删除缺臂；状态必须逐行互斥且穷尽 `planned = complete + authenticated_failure + unresolved`。只有已认证 solver failure 可以按 bounded-risk 合同赋 `[1,1]`；无 source-event 的失败、缺行或不完整 numerical enclosure 都是 unresolved 并使对应比较弃权。对共同 nuisance 子域 `D`，分别最坏化 `mean_i[l(i,j,D)−(10/9)u(i,W,D)]` 与 W 的正分母；两项比较（SLSQP、degree-4 Chebyshev）各有独立的完整分母、dependency/coverage receipt、alpha/路径-TV/finite-plan ledger 和 LCB-to-zero 图。当前 `d06_numeric_error_bound.py` 仅传播**已给定**的 `C/A/f0` 外盒，不能证明 producer 算出的盒确实包含实际 solver/fit 结果。

D11 的有限计划分数可用上述同一批实际 operands 逐行外包，不必先完成任意 RHS 定理；但若结论声称覆盖任意输入方向，该合同必须另给 admissible shape/dtype/domain、输入 exact-unit 或有来源的编码距离 `δ`、每个 runtime primitive 的统一绝对/相对误差与中间动态范围、实际 binary/dispatch/DAG 和 reducer/FMA/次正规数分支，按父边传播并桥接到目标算子。单位方向的界不能乘任意振幅；域外/溢出须拒绝。理论中的有理数 replay 能核算 receipt 数学，不证明实际 device binary 遵循该 DAG，独立 reviewer 也须核验这些前提。

生产诊断的文本流：`pinned E-reference + RunSpec -> same-root RHS/solver events -> residual/contraction/fit/rounding outer boxes -> join by 3-arm paired IDs -> full success/failure/unresolved denominators -> common-f0 memberwise risks -> dependence/coverage + alpha + finite-plan TV -> SLSQP and Chebyshev LCBs`；D11 扩展则为 `actual binary + admissible RHS domain -> runtime DAG/local bounds/ranges -> exact outward propagation + operator bridge -> all-input coverage or ABSTAIN`。现存 producer 原始包、paired IDs、失败事件、真实 `C/A/f0` 来源链、依赖与覆盖审阅、D11 binary/field layout/runtime proof 仍未到位，`NOT_READY/UNCERTIFIED`、`physical_score=null` 不变。

**本轮测试精简。** 删除 `test_optimize_d11_clenshaw_rounding_bound.py::test_report_artifact_and_source_hashes`：它只检查历史 diagnostic builder 的源码/报告 SHA 与 no-clobber；同文件的精确误差包含、算子范数、非法输入拒绝，以及当前 D11 snapshot/gate 测试覆盖活动行为。保留有理 DAG 和 source-byte tamper 的回归，不以历史 report digest 代替当前源码功能测试。Optimize/Wilson 两个相关 reader 文件定向 **20 passed**，`git diff --check` 通过；未运行 PR #6 全套 CPU suite。

### D11 全幅度 RHS：v3 必须弃权，普通 binary64 输出存在首阶段溢出反例

当前判断表为：`degree4_chebyshev | NumPy CPU apply_kernel | all finite complex128 amplitudes | ordinary complex128 | finite RHS below | first G stage | overflow | COUNTEREXAMPLE`。这不外推到每个 backend 或受限输入域。v2 的 exact-unit 与已证明 norm-shell 合同分别保留；D06 有限 panel 也不受此反例影响。未提交实际 binary/dispatch 及节点界的其他 backend 仍为 `UNVERIFIED`。

源码顺序是 `out = (out + a*forward) + b*backward`，`shift` 按 `(z,y,x)` 对应 `d=0,1,2 → axes 2,1,0`；CPU `apply_gaussian_sandwich_cpu` 与 learned-smear 路径共用此首个 `G`。存在一个不依赖选定 link 数值的最坏输入构造：令 `M=DBL_MAX`，选格点 `x` 和一个正向邻点，取一行 unitary link 的 3 个复元素；至少一个模长不小于 `1/√3`，再从 `{1,−1,i,−i}` 选相位 `s` 使 `Re(U_aj s)≥1/√6`。输入仅令 `v_a(x)=M`、`v_j(x+e_d)=sM/2` 非零。若该方向长度至少 3，首个 `G` 的目标实部须加上至少 `0.1M/(2√6)`；该增量远大于 binary64 RN-even overflow threshold `2^970`，所以中间结果溢出。输入本身全为有限 complex128。更简单的 `16³`、identity-link 常数模控制给出 `Gv=8v/5`，也在首个 G 发生溢出。现实现不按 amplitude scaling、overflow marker 或扩展输出编码返回误差有界结果。

**源码入口重放（本轮）。** 用 `apply_gaussian_sandwich_cpu([0,.25,.5,.75,1], I_3 links on 1×1×1, field=DBL_MAX for all 3 colors, alpha=.1, steps=2)` 并启用 NumPy `over='raise'`，在仓库 CPU 入口实际复现 `FloatingPointError: overflow encountered in add`。这验证当前函数路径确有首阶段溢出；它是算术反例重放，不是物理样本或 backend-wide proof。

因此不能把一个只指定 binary64 输入域和 DAG 的 receipt 当作全幅合同。`verify_d11_runtime_arithmetic_receipt` 的 v3 `all_finite_encoded_rhs` 现保留为诊断 schema，但一律返回 `ABSTAIN_RUNTIME_CONTRACT`，原因是 schema 没有可重放的 overflow-capable 输出表示和终端误差规则；v2 的单位向量与 norm-shell 分支不受影响。若要恢复通过路径，须另定版本化输出表示（例如 mantissa/exponent 并给精确 decode 规则），证明全 DAG 的重标度、丢失低幅分量和最终解码误差；只在内部缩放而最终仍写普通 complex128 不足以表示超出 DBL_MAX 的目标结果。若研究合同实际只需任意方向，应明确限制到 exact-unit 或有来源 `δ` 的 norm-shell，而不能称作任意幅度。

**以后若继续实现全幅域。** 新 schema 必须先声明输出编码、decode 语义和超范围目标的误差度量；输入幅度上界 `B=ceil(sqrt(K)M)` 仍按整数算术计算。reader 必须重放全 DAG 的输入/中间/输出范围与舍入，包含全零、次正规、归一化/反缩放、动态分支和最终解码；输出格式不能表示目标值时须作为显式失败终态返回，不可用一个有限数伪装近似值。普通 complex128 输出的现行 G 路径由上方反例排除。v2 的 exact-unit 或有来源 norm-shell 是可行的缩域合同，仍须实际 dispatch、节点 proof bytes 与独立 review。

沿用 v2 字段，新增 `arithmetic.scaling_policy`（`none` 或 `all normalization and rescaling included in DAG`）与 `reassociation_policy`（`fixed instruction order` 或 `all permitted orders covered`）。逐 dispatch 记录 backend/architecture、舍入、FMA、归约、除法、FTZ/DAZ 和下溢项。在 proof bundle 增加 `dispatch_binary_b64`、`dispatch_kernel_b64`、`runtime_config_b64`、`compiler_flags_b64`，分别匹配 dispatch 中四份 SHA。独立 reviewer 需核实实际加载的 binary、库及 kernel，重放 DAG 和各节点的范围/舍入证明。文本诊断列 scope、B、每节点 range/error、E_DAG、ηB、总界、每个允许 dispatch 的收据或弃权原因。临时结构 fixture 已通过 snapshot 重放，并确认沿用单位预算或替换 binary 字节均弃权；既有 D11 定向回归 6 项通过。当前无生产 dispatch 收据，任意非零幅度的同预算优化优劣亦未由该检查确定。D06 有限 panel 仍可单独推进。

### 2026-12-05 Astra 补齐输入规则：D04/D06 同源外包与 D11 runtime 域

**D06 可执行顺序。** 继续保留 trainable-W、同预算 SLSQP 和固定 degree-4 Chebyshev 三臂以及两项并列比较。producer 先 pin 同一个 immutable root 内的 candidate-blind D04 reference、RunSpec、E/split/block/arm 计划和数值执行清单；三臂以 `(root,split,block_id,arm)` 左连接，每个 arm/block/time 都输出原始 `C/A/f0` 字节范围、端序/dtype/unit、exact/outward endpoints、拟合/solver 状态、原系统 residual 与可验证的逆范数/收缩误差界。`d06_numeric_error_bound.py` 只传播提供的外包，不证明 producer 的盒包含真值；因此 reviewer 须从 residual、拟合规则及实际算术重建 `C/A/f0` 包，而不是只比较 nominal。

planned 行必须逐 arm 恰落在 `complete | authenticated_failure | unresolved` 之一。只有带独立事件来源的 solver failure 可在 planned 分母记精确 loss `[1,1]`；缺行、重复、错臂、来源不明失败、非正 A/f0 或无法验证的数值区间均为 unresolved 并使相关比较弃权。保留同一个 common-f0 成员贯穿全部 arm/block/time 和允许子域 $D$，按 `(D,block_id)` 成对计算 SLSQP 与 Chebyshev 两项 LCB；分别给完整分母、依赖/coverage/alpha/path-TV/finite-plan 账本。不要用成功行平均、行号配对、各自最有利的 reference 子域或 nominal 落在盒内来宣称通过。

**D11 的理论域边界。** 当前 v2 exact-unit/norm-shell 能支持受限方向域的条件算术合同；普通 complex128 输出无法对任意有限振幅 RHS 表示可能超出范围的结果，现 v3 必须 `ABSTAIN_RUNTIME_CONTRACT`。不得把单位向量绝对误差乘振幅来声称全幅覆盖。若合同真的要求全幅域，下一版本必须定义可重放的 scaled/exponent 输出、encode/decode 误差、全零/次正规/溢出分支与显式不可表示终态，并把缩放/反缩放全部计入 DAG；若不扩展输出编码，就限定到有来源的 unit/norm-shell 域。任一路径仍要将 actual binary/dispatch、field header/layout、每节点误差与范围、全部 reducer/FMA/FTZ/DAZ 分支及 independent review 绑定；结构与有理数重放不等于生产执行证明。

**agent 交付的诊断表。** D04/D06 逐行列 `root | split | block_id | arm | time | source byte range | C/A/f0 intervals | residual-to-solution/contraction/rounding enclosure | terminal state | paired comparator contribution`；按 arm 报 `planned/complete/authenticated_failure/unresolved`。另列两项基线各自的 LCB、statistical/path-TV/finite-plan 半径、`r_star` margin 与对应依赖/coverage receipt。D11 列 `dispatch | binary/hash | field shape/dtype/layout | input domain | node | range | local ε | parent gain | propagated error | proof/review status`。缺 source package 时输出相同表头、端点 `NOT_COMPUTED` 和缺项行；不重跑同类 synthetic optimizer，也不把合成图标作 production。

文字流程：`pinned D04 E-reference + RunSpec -> one-root C/A/f0 raw slices -> residual/fit/rounding outer boxes -> paired block-ID join -> complete/[1,1] authenticated failure/unresolved -> both SLSQP and degree-4 risk LCBs + coverage/dependence ledger -> compare to frozen r_star`；`D11 runtime domain -> actual binary/dispatch + field layout -> node-wise range/error proof -> exact outward replay -> restricted uniform claim or ABSTAIN`。本轮只精简重复/版本敏感测试并推进 Wilson v7 bridge；Optimize 未取得新的 production E/operand/cost/runtime receipts，D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed data closed。

### 2026-12-05 Astra 数值外包的可复算充分条件

D06 的 solver solution-error 可采用左预条件 Neumann 证书作为一条充分路线。对实际有限维系统 $Dx=b$、近似解 $\hat x$ 和固定预条件器 $H$，若在声明的同一向量/算子范数中从实际矩阵证明 $\|I-HD\|\le\theta<1$，并用原系统重算残差 $r=b-D\hat x$，则
\[
\|x-\hat x\|=\|D^{-1}r\|\le\frac{\|Hr\|}{1-\theta}.
\]
必须把 $D,H,r,\theta$ 的字节来源、边界/奇偶布局、范数定义、kernel 舍入外包以及 residual 的 outward 上界一起绑定到该 `(split,block,arm,time)`；solver 自报停止阈值不能替代重算 residual 或对 $\theta$ 的证明。若相关函数为 $C=x^\dagger\Gamma y$，由 $\|x-\hat x\|\le\epsilon_x$、$\|y-\hat y\|\le\epsilon_y$ 得
\[
|C-\hat C|\le\|\Gamma\|\bigl(\epsilon_x\|\hat y\|+\|\hat x\|\epsilon_y+\epsilon_x\epsilon_y\bigr).
\]
多传播子收缩按逐因子替换的 telescoping bound 传播；$A,f_0$ 的拟合输出再通过冻结 fit map 和显式 fit-window/协方差支持集作有向区间映射。由此可把外包输入现有 `derive_q_interval_bounds`，但不声称本 reader 已验证 producer 的残差、反演算子、迭代舍入或拟合支持集。

**历史选择（已由顶部 v4 production gate 取代）。** 该条当时将 v2 source-bound norm-shell 作为 admissible RHS 域；随后已有 v4 scaled-output reader 与 layout-bound gate，当前应以本 TODO 顶部 v4 全幅合同为准。历史理由与旧结论留作审计，不代表现行生产接口。

文字诊断：`同根 raw operands -> 重算原系统 residual -> verify ||I-HD||<1 -> solution ε -> C contraction bound -> frozen fit map -> C/A/f0 outward boxes -> paired SLSQP/Chebyshev risks`；D11 表逐节点显示 `range, local ε, parent gain, accumulated ε, runtime hash/reviewer`。在生产 package 缺失时行值应为 `NOT_COMPUTED`，不重复生成 synthetic optimizer 图。D04 reference、三臂执行记录、配对 IDs、失败分母、依赖/coverage 收据和 GPU dispatch 仍未到位，故保留 `NOT_READY/UNCERTIFIED`、`physical_score=null` 与 sealed-data 闭锁。

**本地算术入口已接线。** `d06_numeric_error_bound.py` 新增 `derive_neumann_solution_error_bound` 与 `derive_bilinear_form_error_bound`：对已声明为向外上界的 binary64 输入按精确 Fraction 重算 $\epsilon_x=\|Hr\|_2/(1-\theta)$ 与 $\|\Gamma\|_{2\to2}(\epsilon_x\|\hat y\|_2+\|\hat x\|_2\epsilon_y+\epsilon_x\epsilon_y)$，向外舍入结果；若误差上界不能表示为有限 binary64 则返回 `ABSTAIN_*_OUTSIDE_BINARY64`。两者明确输出 Euclidean 2-norm/induced spectral norm 合同；原先“任意相同次乘范数”对复内积的 Hölder 配对并不足够。它不验证 `D,H,r,Γ` 的真实 bytes、$\theta$ 收缩证明或 residual producer，因此结果仍是条件算术，不是 source receipt。只在现有 `tests/test_optimize_d06_numeric_error_bound.py` 增加一个组合回归（精确 Neumann 值、bilinear 传播、$\theta\ge1$ 拒绝），没有新增测试文件；该文件定向回归 **7 passed**。

### 2026-12-05 Astra 对生产 join 与 D11 runtime 合同的补充

**D06 planned-ID join 已实现，生产重算仍未完成。** `source_reader.py` 现在从三个 immutable route snapshot 读取同一份、由外部 `expected_run_spec_sha256` 固定的 RunSpec；要求其 planned IDs 有序唯一，并与三臂 q matrix 的 block IDs 精确相等。相同 captured root 的 cost ledger 必须逐臂逐 ID 覆盖全计划，terminal ledger 与 RunSpec 的 seed/root 也要吻合。`planned_block_join` 输出 `planned_block_by_arm` 分母及两个 source digest，状态明确为 `STRUCTURALLY_JOINED_NOT_AUTHENTICATED`。这关闭了“三臂和 block-chain 一起漏掉同一个 ID、仅 route 间一致检查发现不了”的软件缺口；没有把结构自洽误称为来源认证。

失败规则也已收紧：当前 ledger 的 `failed` 只是未认证标签，不具独立 solver-event/source authority，因此 reader 直接 abstain，不会凭 q mask 或成本行把该臂的 loss 记为 `[1,1]`。`valid` 只表示结构终态已填；实际 solver 事件真实性仍须后续的独立失败凭据与 review source。未完成的接口要让每个 `(block_id, arm)` 终态覆盖全四个固定 time slots；任一缺测/错臂/重复/未认证失败均 unresolved 并弃权。现有两条最小回归只测共同遗漏与 unsigned failure，沿用原有 `test_optimize_evidence_adapter.py`，没有新建测试文件。

**同源生产重算的剩余边界。** reader 仍消费聚合 q；它尚未从同一个 immutable root 重算 raw `C/A/f0` 外包、拟合/舍入支撑、原系统 residual/solution error、`q` 区间与 numeric-enclosure provenance。后续 producer 必须附 source byte range、dtype/endianness/浮点位型、residual contraction bound、fit support、共同 reference/f0 member、依赖图与 coverage receipt；按 planned ID 左连接后再对两项比较分别计算分母和 LCB。对失败状态，须验证独立 event bytes、预注册失败码、执行身份和 reviewer 决定，才能将其改判为 authenticated failure。缺失源包不得用 synthetic 结果替代。

**同源数值外包的闭合方式。** `derive_neumann_solution_error_bound` 给出条件 $ε_x=\|Hr\|_2/(1-\theta)$，要求实际同一范数下验证 $\|I-HD\|_2\le\theta<1$ 并对原系统重算 residual。继续按逐因子 telescoping 传播到 correlator contraction，随后由冻结 D04 reference/fit-map 对共同拟合窗口和所有允许 fit branches 向外传播到 $C,A,f_0$；逐时 $A,f_0$ 下端触零即 abstain。三个 arm 必须共享同一个 $f_0$ 成员/置信集合，在所有共同可行子域先按 planned block 配对、再取最不利子域。`d06_numeric_error_bound.py` 目前只从给定 boxes 传播到 $q$ 与 bounded risk，不产生/验证这些原始 boxes；producer 要附 source byte range、dtype/endianness、residual/error provenance、fit support、valid/failed/unresolved denominator 和对同源 root 的 slice hashes。依赖图、初始律 TV、coverage theorem 与 alpha 分配由独立审阅，不能从三路线 ID 相同推出。

**D11 输入域和运行时。** 固定 shape/系数/DAG 时，数学上没有必须采用无界 exponent 的要求；有证明足够宽的有限 exponent 域即可覆盖声明的有限 norm-shell。普通 complex128 输出对任意 finite-amplitude RHS 仍被首个 $G$ 的溢出反例排除；若“任意输入”指任意方向，可采用 exact-unit 或 source-bound norm-shell 的 v2 uniform claim；若指全幅 finite binary64，须另实现有明确 decode 规则的扩展输出并覆盖 overflow/underflow/cancellation，否则保留 v3 `ABSTAIN_RUNTIME_CONTRACT`。现有 reader 会重放有序 DAG 与 receipt 字段，但 `division_path/reduction_order` 声明和 proof-byte hash 不等于实际 backend 逐指令证明；每个允许 dispatch 仍须绑定 binary/kernel/runtime/config/compiler bytes、complex division 与 reduction/FMA/FTZ/DAZ/subnormal 的节点局部界、各节点可达范围以及独立复核。已知本机 NumPy `complex128 / 12` 的单分量误差高于 $1u$，所以不得复用旧的单次舍入预算；对 dispatch 无法固定或 node proof 不全者 fail closed。

图文诊断只保留一个模板：

```text
frozen D04 reference + RunSpec planned IDs
  -> one immutable root: raw C/A/f0 slices + solver/event ledger
  -> left join (planned block, arm, time)
  -> complete | independently authenticated failure | unresolved
  -> recompute residual/contraction/rounding -> outward C/A/f0 -> common-f0 risk boxes
  -> dependence/initial-TV/coverage/alpha ledger -> SLSQP LCB and degree-4 LCB
  -> compare each with r_star=10/9, else ABSTAIN

D11 dispatch bytes + declared unit/norm-shell domain
  -> fixed instruction DAG -> per-node range/local epsilon/parent gain
  -> outward propagated error + operator/encoding bridge -> independent review or ABSTAIN
```

空 package 的诊断表固定列 `planned_id | arm | time | raw source slice | C/A/f0 interval | residual proof | solver terminal | failure authority | paired denominator | dependence/coverage | LCB`；所有端点标 `NOT_COMPUTED`，分母标 `1/0/0/1` 仅可表示“该 package source 缺失”的 intake 状态，不能冒充计划 block 数。现有 D06 两项 comparator、共同 bounded block-risk estimand、$r_*=10/9$ 与 `physical_score=null` 均不变。

**本轮定向验收。** `test_wilson_f_lane_two_sector_fit_candidate.py`、`test_wilson_f_lane_transfer_trace_reader.py`、`test_wilson_spectral_q_bound_reader.py` 与 `test_optimize_d06_numeric_error_bound.py` 合计 **45 passed**（删除两项历史报告回归后）；`py_compile` 与 `git diff --check` 通过。未运行全仓库套件或 GPU/MPI。

### 2026-12-05 D06 planned-ID join 与未认证失败 fail-closed

`_read_d06_plan_and_terminal_ledger` 把 RunSpec planned IDs 作左表，逐 route 绑定相同 captured RunSpec/cost-ledger bytes、外部 RunSpec SHA、seed plan、split/arm/time 顺序和三臂逐 block ledger；q reader 要求观测 ID 集逐项等于计划表。输出诊断为 `STRUCTURALLY_JOINED_NOT_AUTHENTICATED`，列出计划分母、RunSpec/ledger digest 和未认证状态。成本账本 `failed` 标签没有独立 solver-event authority，因此直接导致 D06 abstain；只有后续增加独立事件来源、身份与 review 验证后才可按 `[1,1]` 记失败，当前实现不伪造认证。

最小负控在原 adapter fixture 中验证：保留 RunSpec/cost-ledger 全计划，同时从全部 route 共用的 q matrix 与 block-chain ID 列表删掉同一个 block，读取器因 plan mismatch 拒绝并输出缺失 ID 数/样例及整项 unresolved 分母；另一个负控验证未认证 `failed` ledger label 被拒，并按 arm 列出 valid、未认证失败声明和 unresolved。没有新增测试文件，也未扩展重复 schema panel。定向命令 `python -m pytest -q tests/test_optimize_evidence_adapter.py tests/test_optimize_snapshot_reader.py tests/test_optimize_d06_numeric_error_bound.py --tb=short`：**52 passed**。本地流程图：`RunSpec IDs -> per-arm terminal ledger -> q IDs/mask -> complete denominator, or annotated ABSTAIN with missing IDs and per-arm unresolved counts`。

尚缺同根真实 raw `C/A/f0` 与 numerical enclosure 生产输入、独立 solver-failure event authority、共同 reference/f0 覆盖、依赖/coverage 收据、实际 optimizer 运行与 D11 dispatch proof；因此软件 join 闭合不提升生产证据等级，D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-05 Optimize 共同 reference 外包与 D11 输入域边界冻结

**D06 可复算合同。** 三臂必须从同一 immutable source root 左连接相同的 `(RunSpec, split, block_id, time, arm)` 计划表。每臂每块每个冻结时间点外包 $C,A,f_0$，只有 $A_L>0$ 且 $f_{0,L}>0$ 才传播
\[
q=\frac{C}{A f_0},\qquad \ell(q)=\min\{(q-1)^2,1\}.
\]
先用正分母区间的端点传播 $q$，再对整个 $q$ 区间传播 $\ell$：区间含 $1$ 时下端为 0；区间含 $q\le0$ 或 $q\ge2$ 时上端为 1；其余端点值由单调支路给出。独立 solver-event 字节和 authority review 通过的失败臂整块记 `[1,1]`；仅有 ledger 的 `failed` 字符串、缺行、重复 ID 或 unresolved 不构成失败观测，关联比较应 abstain 并留在完整 planned 分母。

所有 arm/block 共用同一个 $f_0$ 可行成员 $D$。先在每个 $D$ 上对完整计划求均值，再对 nuisance domain 取最坏值：
\[
L_W=\min_D\frac1n\sum_i l_{iWD},\qquad
L_a=\min_D\frac1n\sum_i\left(l_{iaD}-\frac{10}{9}u_{iWD}\right),
\]
其中 $a$ 分别为同预算 SLSQP 和固定 degree-4 Chebyshev；不得逐块拼接不同的最佳 reference。当前保留三分量 widths $(1,19/9,19/9)$，bounded-block single-event alpha 预算为 `.010 + .001 + 3×.013 = .050`（reference、path-TV、三项 score 分别列账）；颜色数 $\chi$ 的半径按
\[
r_{N,j}=\sqrt{\frac{\chi\log(1/\alpha_j)}{2n^2}\sum_i w_{ij}^2},\qquad
B_{TV,j}=\frac1n\sum_i w_{ij}\delta_i
\]
计算，并从端点下界扣除 $r_{N,j}+B_{TV,j}$。该结论只在实际三臂分数对应的 dependency/color theorem 和覆盖 receipt 被证明后有效；相同 IDs 不蕴含独立。

**D11 runtime contract 的可声明范围。** 当前 [`d11_runtime_arithmetic_contract.py`](d11_runtime_arithmetic_contract.py) 已有 v2 exact-unit / certified norm-shell schema、有序 DAG 有理误差递推、source proof-byte digest、dispatch 和 review claim 绑定。令 $u$ 是精确目标单位方向，$v$ 是送入 dispatch 的编码向量且 $\|v-u\|_2\le\delta$；$T$ 是 canonical 算子，$\widetilde T$ 是实际系数定义的精确算子，$E_{out}$ 外包 DAG 返回值相对 $\widetilde T v$ 的舍入误差，并令 $\|\widetilde T-T\|\le\eta$。则两个目标分别满足
\[
E_j=e_j+\sum_p L_{jp}E_p,\qquad
\|\widehat{\widetilde T v}-Tv\|\le E_{out}+\eta(1+\delta),\qquad
\|\widehat{\widetilde T v}-Tu\|\le E_{out}+\eta(1+\delta)+\|T\|\delta.
\]
第二式才包含输入方向误差；第一式只比较编码输入下的两个算子。这是对“声明域内任意 RHS”的统一合同；不是对有限样本 panel 的插值。local bounds 必须覆盖 exact 与 rounded parents、pre-round intermediate 和存储值，并交代 binary/ISA、complex division、FMA、reduce 顺序、overflow、渐进下溢/FTZ/DAZ。receipt 的哈希、字段 replay 和身份声明不认证这些前提。

全体 finite binary64 输入幅度的 v3 仍必须拒绝：无缩放的首级 $G$ 乘法可在最终 operator 输出本应有限时先中间溢出。若以后确需全幅域，可实现线性 map 的 mantissa/exponent scaled I/O（例如把 $v=2^e\tilde v$、执行有界范数的 $T\tilde v$、以不物化 $2^e$ 的编码返回），但必须将输入解码、取消相消、每个 dispatch 及输出转换的误差都纳入同一 DAG；在此之前 exact-unit / source-bound norm-shell 是唯一可声明域，不能把 v3 标成已完成。

**文本诊断与剩余工作：** `one RunSpec/root -> raw C/A/f0 slices -> paired planned-ID join -> exact/residual/fit enclosure -> common-f0 D -> W/SLSQP/Chebyshev LCB + full denominator -> actual dependence/coverage receipt`；`D11 RHS domain -> exact dispatch/DAG bytes -> per-node range/e_j/L_jp -> rational replay -> operator/encoding bridge -> independent review`。生产 raw slices、真实 solver failure authority、dependency/coverage receipt、actual dispatch bytes 和独立复核均未提供，端点仍 `NOT_COMPUTED`；Optimize 的生产状态继续 `NOT_READY/UNCERTIFIED`。

**本次测试代码精简。** `test_optimize_draft_plan.py` 保留逐项 source/artifact SHA 遍历，删除 11 条重复写死 snapshot 文件名的断言；完整计划定义和 no-launch 约束仍由第一个测试覆盖。未删除 D06 区间传播、D11 overflow 负控或任何生产 reader fail-closed 检查。

### 2026-12-05 当前工作树的输入盘点与 D11 局部舍入复核

本次限定盘点 PR #6 工作树的 `data/` 与已保存 task outputs：`data/` 只有三份 `16c32` Wilson convenience configs，没有 Optimize E/reference、paired solver/event 或生产 link/runtime package；`results/optimize_gaussian` 约 271 MiB，包含已保存的 CPU/合成诊断，不等于 production operands 或 solver receipts。这个局部盘点不排除其他获准来源，但当前 task reader 可消费的 production root 仍未出现，D04/D06 的 raw slices、失败 authority、依赖/coverage receipt 与数值 enclosure provenance 均保持 `NOT_COMPUTED`。

同时以当前 Python/NumPy 2.5.1 重新调用既有 `complex_division_control()`：输入 `0x1.c230e4c91c231p-4` 的 `complex128 / 12.` 输出 `0x1.2c20988612c20p-7`，精确有理数商的 binary64 最近舍入值是 `0x1.2c20988612c21p-7`，误差比为 $9007199254740992/7919843669033521>1u$、且小于 `2u`。现有 Y callback 条件模型因此使用 `2u+2\eta`；相应最小负控已在 `tests/test_optimize_local_learned_smear_y_roundoff_bound.py::test_native_complex_division_control_exposes_single_rounding_miss`，并不声称当前 NumPy、BLAS、GPU 或编译器普遍满足此界。实际 dispatch 的逐指令 range/local-error receipt、完整 $G^2P_4G^2$ 外层舍入、source-root 和独立 runtime review 仍缺；v2 只覆盖声明的 exact-unit/norm-shell，v3 全幅 binary64 仍应弃权。

文字状态流：`local diagnostic files -> no production Optimize root in bounded workspace inventory -> E/C/A/f0 and solver events NOT_COMPUTED -> no D04/D06 score LCB`；`current NumPy counterexample -> conditional 2u+2η Y term -> focused regression exists -> actual backend proof absent -> D11 runtime claim remains ABSTAIN/draft-only`。本次未新增测试文件，也未读取 sealed data 或运行 GPU/QUDA。

### 2026-12-05 D11 实数分量除法候选与当前 CPU 复核

为避免把 NumPy complex-array `/12` 的观测误差直接带入每个 Y 节点，当前 CPU Y callback 和 D11 Chebyshev 基线 `/6` callback 改为先保留复数 numerator，再对 `.real`、`.imag` 数组分别调用实数标量除法；primitive-DAG 诊断同步记录为每个复数输出分量两次实数除法。旧路径的负控仍保留：输入 `0x1.c230e4c91c231p-4` 经 NumPy `complex128 / 12` 得 `0x1.2c20988612c20p-7`，精确商最近舍入为 `0x1.2c20988612c21p-7`；新分量路径对实部和虚部均给出后一个值。该单点只能证明路径差异，不证明任意输入正确舍入。

除法节点采用保守上界 `3u/2 + η`：这覆盖 correctly-rounded binary64 real divide 的 `u+η`，也覆盖乘以最近 binary64 `1/12` 倒数时系数误差与一次 RN multiply 合成的 `(3u/2-u²/2)|x/12|+η`。固定 `4^3`、单 RHS、先暂置 stored-link radius 为零的模型数值为 `α=1.653767329262401×10^-15`、`β=3.045691974903365×10^-322`；实际有链接表示扰动时仍用运行报告从链接字节计算的 radius。该预算仍是条件模型：实数除法具体 binary/dispatch、3×3 matmul 的 reduction/FMA、全体 $G^2P_4G^2$ 外层算术和 production reviewer 均未封存验证，故不得将该改动标作 runtime uniform receipt，也不解除 norm-shell 域约束。

文字诊断：`旧 complex /12 counterexample >1u -> CPU helper splits real/imag -> probe matches exact-rounded real quotient -> conditional Y envelope changes 2u+2η to 3u/2+η -> 54 focused roundoff/Chebyshev/primitive-DAG/Clenshaw/operator-audit tests pass -> backend receipt/review absent -> D11 production remains NOT_READY/UNCERTIFIED`。本轮没有新增测试文件；只在既有 roundoff 测试内增加一条组件路径断言。测试覆盖是 CPU/fixture regression，不替代 binary/ISA/runtime producer proof。

### 2026-12-05 bounded-risk 的 Markov 覆盖定理与先验可行性

除现有 source-bound dependency graph 方案外，可在观测前固定直接作用于**实际长度 5 配对 block 状态链** $Q$ 的 Markov 路线；不得把底层 gauge-chain gap 不加证明地当作 block-chain gap。令 $z_W=\ell_W$、$z_a=\ell_a-(10/9)\ell_W$，其中 $a$ 分别为同预算 SLSQP 与 degree-4 Chebyshev。若 nuisance/reference 集 $D$ 由候选盲来源固定，对每个 block 定义确定性的下包络 $g_j(X_i)=\inf_{d\in D} z_j(X_i;d)$（数值外包时使用已证明的 score 下端）；则 $E_\pi g_j\le\inf_{d\in D}E_\pi z_j(\cdot;d)$。这个 blockwise inf 只构造更保守的 LCB，不改变 common-reference estimand；若不能对整个 $D$ 认证 inf，或训练/调参使函数依赖确认路径，则必须改用已证明的 uniform bound/joint law 或弃权。

Paulin 修正版 arXiv v5 的非可逆 Markov Bernstein 定理（Theorem 3.11）对平稳块链给出；此处 $S_j=\sum_{i=1}^n g_j(X_i)$：
\[
\Pr_\pi\{|S_j-E_\pi S_j|\ge t\}\le2\exp\!\left[-\frac{t^2\gamma_{ps}(Q)}{8(n+1/\gamma_{ps}(Q))V_j+20tC_j}\right].
\]
取 $C_j=w_j$、$V_j=w_j^2/4$（支持宽度 $w_W=1$，$w_a=19/9$），并令 $L_j=\log(2/\alpha_j)$，单侧半径可由
\[
t_j=\frac{20C_jL_j+\sqrt{(20C_jL_j)^2+32\gamma_{ps}(Q)(n+1/\gamma_{ps}(Q))V_jL_j}}{2\gamma_{ps}(Q)},\qquad r_j=t_j/n
\]
直接复算。该定理假设 $Q$ 的平稳分布与实际 block-score 函数成立；非平稳初态先用同文 Proposition 3.15(3.29) 增加 $\delta_{path}=\|qQ^{t_0}-\pi\|_{TV}$ 的整条事件成本，有限计划均值另扣 $B_{TV,j}=n^{-1}\sum_i w_j\delta_i$。因此现有 `.010 + .001 + 3×.013 = .050` 可分别记 D04 联合 reference 事件、路径事件转移及 $W,S,C$ 三个单侧 Markov 尾概率；共享 block 内各臂随机性无需拆开，但三个列的联合放行须用该三项并集界。定理来源：[Paulin, arXiv:1212.2015v5, Theorem 3.11 / Proposition 3.15](https://arxiv.org/pdf/1212.2015)。这是可直接采用的校准路线，不提供生产 $Q$、$\gamma_{ps}$、初态或 TV 数值。

另有不跑数据的必要性筛查。若三项下界分别从样本下端扣除 $p_W,p_a$（统计半径、适用 TV 与其余已计误差），且 $x_W,x_a\in[0,1]$，要同时有 $x_W-p_W>0$ 与 $x_a-(10/9)x_W-p_a>0$，必须满足
\[
\frac{10}{9}p_W+\max_{a\in\{S,C\}}p_a<1.
\]
在等宽 dependency-graph 半径、无 TV/额外误差时，令 $c=\sqrt{\kappa\log(1/.013)/(2n)}$，有 $p_W=c$、$p_a=(19/9)c$，故必要条件为 $n/\kappa>(29/9)^2\log(1/.013)/2\simeq22.54$。不满足时无需继续该预注册 bounded-risk 门；满足仅说明未被这一粗界排除，不代表覆盖或功效通过。

实际 preflight 应使用已选定校准路线的三个向上保守总扣减 $p_W,p_S,p_C$，包含相应统计半径、path-TV/初态偏移、reference 与数值外包误差。若以精确有理数或经向下舍入的和确认 $(10/9)p_W+\max(p_S,p_C)\ge1$，则在 score 支持 $[0,1]$ 下该组 LCB 不可能同时严格为正，可在读取 score outcomes 前标为“此统计判据无功效/不可能放行”。该判断不证明 trainable-W 的真实风险比未超过 `10/9`，也不等价于 SLSQP 或 Chebyshev 物理比较失败；左端小于 1 也只表示未被此必要条件排除。

文字流程：`freeze reference/training -> define actual paired-block chain Q -> prove gamma_ps and initial-TV, or prove source-bound graph -> compute three conservative score-column LCBs and B_TV -> check (10/9)p_W+max(p_a)<1 -> apply all three >0 gates / ABSTAIN`。source root、实际依赖与 coverage 仍由 producer 和独立 reviewer 提供，不能由该定理或模拟补写。

### 2026-12-05 候选报告测试精简与 production intake 边界

从 `test_optimize_candidate_contract.py::test_candidate_contract_report_is_hashed_and_has_text_flow` 删除 README 固定短语和 11 个 snapshot 文件名 allow-list：它们把可变文案和目录枚举锁死，没有增加运行状态证据。仍保留完整实际 artifact-manifest SHA 遍历、`physical_score=null`、状态/分母、receipt schema 与核心 source hashes 检查。本轮没有新增 Optimize 测试。

source reader 可核对 RunSpec、三臂计划/终态和 ID join；`d06_numeric_error_bound.py` 可从给定 `C/A/f0` 盒传播到 q 与风险，但目前没有 producer 从同根原始字节重建这些外盒和 numerical-enclosure provenance。其余 `solver-event` 权威、common-f0/reference 联合覆盖、长度 5 paired-block 的 dependency/initial-TV/coverage receipt 与实际 SLSQP/degree-4 Chebyshev 生产执行仍需接线或外部字节。D11 的实际 binary/dispatch/runtime proof 未提供：生产统一声明保持有限 source-bound norm-shell；若“任意输入”包含任意 finite amplitude，则普通 complex128 输出首级会溢出，只有增加可重放 scaled/exponent 编码并覆盖 encode/decode、overflow/underflow 和逐节点舍入后才能扩大域；当前仍 fail closed。状态 `NOT_READY/UNCERTIFIED`、`physical_score=null`，两项比较都保留。

本轮 Astra 的 AST 重复审查未找到可证明完全重复或被同作用域定义遮蔽的 `test_*` 函数；不按文件名或“stress/diagnostic”标签删除测试。此前移除的报告文案/file allow-list 断言仍已记录；数值、完整分母、receipt 绑定、物理反例和 fail-closed 行为测试继续保留。

### 2026-12-05 Astra 二次核对：D06 与 D11 最小生产 intake

理论合同已经充分决定实现和验收规则，剩余输入均来自 producer/reviewer：D04 的 candidate-blind PP-even/A4P-odd 联合 reference 与覆盖集；D06 每个 `(root, split, block, arm, t)` 同根 `C/A/f0` 字节区间及 residual/solver/fitting/reduction/rounding 的数值 enclosure provenance，完整 paired planned IDs，认证 failure authority 与未解析失败分母，common-`f0` 联合覆盖，以及匹配 score law 的 dependency/initial-TV/coverage receipt。已有的 `C/(A f0)` 向外传播、共同 reference 最坏化和三个 bounded-risk LCB 不可由 summary point values 代替。确认比较固定保留 learned-W 对同预算 SLSQP 与 degree-4 Chebyshev 两臂，`r*=10/9`。

D11 生产 gate 对“任意输入”的声明只接收 source-bound `rhs_layout`、`scope=all_finite_encoded_rhs`、v4 shared-exponent pair ABI、实际 dispatch/DAG/range-error bytes、operator bridge 和独立 review。DAG 误差递推仍用 exact rational replay；原 RHS 单位界须带输入共享指数 $2^e$。exact-unit 或 norm-shell receipt 可以作条件诊断，但不能满足 all-finite production claim。任一布局/范围与 runtime receipt 不一致、未证实际 arithmetic branch 或 reviewer 只复核摘要时即 `ABSTAIN`。

诊断表固定列 `root/split/block/arm/t | C/A/f0 source slice | nominal + outward box | solver/failure authority | paired denominator | dependency/coverage alpha | three LCBs`；D11 另列 `layout axes/dtype/scope | output ABI | dispatch/DAG hashes | FTZ/DAZ | per-node ranges/errors | operator bridge | reviewer`。文字流为 `candidate-blind E-reference -> same-root operands and paired ledger -> source-bound enclosures -> dependence/coverage -> two contrasts + bounded-risk -> decision` 及 `frozen RHS layout -> actual v4 dispatch -> rational DAG replay -> scaled error bound -> operator bridge -> independent review`。本轮未发现可证明冗余的 active numerical/fail-closed test；报告文案、历史 hash、固定文件名和 PNG 外观断言的既有删除继续保留。没有生产 source root 时字段写 `NOT_COMPUTED`，D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-05 Astra 补充：同源伴随残差可收紧 D06 的 C 外包

除现有 Neumann 传播得到的解误差球 `||x-xhat||≤εx`、`||y-yhat||≤εy` 外，同一 RunSpec/slice 若已有可复核近似伴随向量 `z_x,z_y`，可用
\[
r_x=b_x-D_x\hat x,\quad r_y=b_y-D_y\hat y,\quad
s_x=\Gamma\hat y-D_x^\dagger z_x,\quad
s_y=\Gamma^\dagger\hat x-D_y^\dagger z_y,
\]
构造
\[
C_0=\hat x^\dagger\Gamma\hat y+r_x^\dagger z_x+z_y^\dagger r_y,
\qquad |x^\dagger\Gamma y-C_0|
\le \epsilon_x\|s_x\|+\epsilon_y\|s_y\|+\|\Gamma\|\epsilon_x\epsilon_y.
\]
该恒等式不要求 `D` 或 `Γ` Hermitian；由 `D_x(x-\hat x)=r_x`、`D_y(y-\hat y)=r_y` 展开后仅余两个伴随残差项与双线性交叉项。它是可选的更紧数值 enclosure，不改变风险 estimand，也不要求额外生产 solve；只有当所有 residual、`Γ`、范数和 contraction 舍入界都绑定同一 source root/slice，且伴随向量与误差球来源可审时，才能与原外盒取交。无法证明时继续用原始保守盒；不得因点估计变窄而放宽 coverage。

若后续实现该可选路线，最小新增检查只需在既有 `d06_numeric_error_bound` 测试中加入一个精确复有理、非 Hermitian `2×2` 系统，直接比较真值与上述外界；交换任一 `†` 方向的负控必须失败。不需要新增测试文件或随机 sweep。当前 D06 的 source-bound `C/A/f0`、paired planned IDs、认证失败分母、数值 enclosure provenance 与依赖/coverage receipt 仍等真实 producer bytes 和独立 review；诊断流程为 `same root/slice -> primal/adjoint residuals -> intersected C box -> common f0 -> paired risk LCBs -> coverage/review`，所有无生产值字段标 `NOT_COMPUTED`。

**D11 v4 输出语义收口。** v4 的 `scaled_rhs_norm_upper_exact` 明确表示共享指数缩放后的 mantissa-space 范数上界，避免消费者把它误当作原始 RHS 范数；误差上界也以 mantissa-space 为单位，物理绝对误差须保留同一个输入指数 $e$。这一字段更名只修正文义，不改变 D11 的 v3 fail-closed、v4 rational replay 或“runtime 未认证”状态。现有 runtime 测试只增加了字段语义断言，没有新增测试函数。

### 2026-12-05 Astra 补充：D06 非 Hermitian contraction 的加权 Schur 证书

对同一 source slice 的有限维系统 $Dx=b$ 与左预条件器 $H$，令 $T=I-HD$。不要求 $T$ Hermitian。若能从同一矩阵字节给出向外元素界 $B_{ij}\ge |T_{ij}|$，并给出正有理向量 $u,v$、非负有理数 $a,b$，逐项验证
\[
Bv\le a u,\qquad B^\mathsf T u\le b v,\qquad ab\le\theta^2<1,
\]
则加权 Schur 检验给出 $\|T\|_2\le\sqrt{ab}\le\theta$。于是现有 Neumann 路线可用 $\|x-\hat x\|_2\le\|H(b-D\hat x)\|_2/(1-\theta)$，再将同源 primal/adjoint 半径传播到 $C/A/f_0$ 外包。已把精确有理 replay 接入 `derive_weighted_schur_contraction`；它核对 stored binary64 矩阵、权向量和因子的精确有理不等式并回传输入摘要，但 `source_inputs_authenticated=false`，因此没有真实 $D,H$、舍入界和 producer/reviewer 字节时仍只是条件计算。

不能把最大行和当成 Euclidean 收缩证据：$T=\begin{pmatrix}3/4&0\\3/4&0\end{pmatrix}$ 的最大行和为 $3/4$，但 $\|T\|_2^2=9/8>1$。诊断表应列 `root/slice | D,H hashes | B hash | u,v,a,b,theta | row/column inequalities | residual hash | derived epsilon_x | C/A/f0 endpoint | reviewer`；任一不等式或 source binding 缺失即 `ABSTAIN`。正反例仅并入既有 `test_optimize_d06_numeric_error_bound.py`，没有新测试文件/函数或随机 sweep。

**公开数据候选仍不匹配生产合同。** [NPLQCD Zenodo 20433639](https://zenodo.org/records/20433639) 的页面列出 pion operator-matrix HDF5，描述为 $N_{cfg}=16{,}368$、$N_t=24$，并提供 3.2 GB unblocked 文件；它不是本项目冻结的 S16T16、$N_t=16$、PP$_{n=0,8,16}$/local A4P candidate-blind D04 E-chain 包，页面也没有 D06 三臂 solver events、paired block IDs 或失败 authority。只可作为不同几何上的格式/方法参考，不能填 D04/D06 的生产 receipt。故 D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`；当前可继续的生产动作是接收一次获准 immutable root 并按既定表重放，不再扩展合成 optimizer 面板。

### 2026-12-05 代表性图文诊断复核

本轮从已有本地输出中只保留三份能约束方法选择的报告，没有新增测试文件或测试函数。

| 报告 | 已观察诊断 | 可支持的结论 |
|---|---|---|
| [同预算 local learned smear 与全局 SLSQP/Chebyshev](local_learned_smear_same_budget_cpu_20261203_v1/README.md) | 12 个训练和 64 个 held-out synthetic `2³` SU(3) 场；local sigmoid 与全局 degree-4 SLSQP 均以 160 次 callback 为上限，实际分别使用 160 与 61 次。held-out operator-mimic loss 分别为 `5.10×10⁻⁴`、`7.83×10⁻⁴`；固定 Chebyshev 为 `6.31×10⁻²`。local 模型有 8 个拟合参数，全局为 4 个。准备合成输入约 0.067 s；local/global solve 分别约 0.079/0.026 s；整项流程约 0.584 s。 | 这组自选 in-family teacher 数据支持“局部控制类可表示该合成目标”的机制假设；它不证明物理 D06 风险优于 SLSQP，参数数和实际 callback 数也不同。生产判据仍是冻结 D04 reference 下配对 block-risk，并同时比较 SLSQP 与 degree-4 Chebyshev。 |
| [binary64 最小 subnormal 下的 Y/full-smear 残差](local_learned_smear_subnormal_domain_20261203_v8/README.md) | 对最小 subnormal `η=2⁻¹⁰⁷⁴` 的七点 stencil，精确输出系数为 `(1/2,1/12,…,1/12)`；任意逐分量 binary64 输出的相对残差下界为 `√(7/24)≈0.5401`。在当前 CPU 上扫过 65 个 one-hot 幅值，并达到该量化下界。 | 全 binary64 输入域上不可能有小的、纯相对误差界。D11 v4 的 shared-exponent 输出与绝对 underflow 项是合理合同；实际 GPU dispatch、FTZ/DAZ 与 runtime receipt 仍未验证。 |
| [空间变化 rational-SU(3) Y 原语账本](local_learned_smear_y_stencil_dag_20261203_v6/README.md) 与 [noncommuting full-smear 对照](local_learned_smear_same_y_full_20261203_v6/README.md) | 两个 RHS 的小格点 CPU fixture 记录了空间变化复 SU(3) links、系数与观测 complex128 节点的 exact-dyadic 对账。正性推导仅逐项成立；非交换局部控制之间没有普遍 Loewner 次序。 | 这是点输入/点算术账本，不是 outward-rounded 全域误差证书，也不替代实际 dispatch/DAG、operator bridge 或物理风险比较。 |

图文流：`冻结 synthetic teacher -> 配对 callback 上限 -> held-out operator loss 与成本 -> 仅作表达能力诊断`；`任意 binary64 RHS -> subnormal 量化反例 -> shared-exponent 或受限动态域+绝对误差项 -> runtime proof 仍待生产`。本地报告不提供同源 `C/A/f0`、paired production IDs、失败 authority、依赖/覆盖收据或独立 review；D04/D06/D11 保持 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

![Learned local smear 与全局 SLSQP 的 synthetic held-out operator loss](local_learned_smear_same_budget_cpu_20261203_v1/learned_vs_global_slsqp.png)
![binary64 subnormal 边界上的逐点残差](local_learned_smear_subnormal_domain_20261203_v8/subnormal_residual_domain.png)

### 2026-12-05 D11 v4 任意有限 RHS 绑定 field layout

生产入口现要求 `rhs_layout` 与 runtime receipt、review、proof bundle 一起进入同一 immutable source snapshot。layout 声明精确的 shape、axes、dtype、scope，并把自身哈希并入 source root；reader 要求它与 link manifest 关联，且与 v4 runtime `input_domain` 的 shape/dtype/scope 完全相同。这样任意输入的范围由 source-bound field layout 固定，不能由 runtime receipt 自报一个较小 shape/domain。非字符串 dtype/scope 也在集合查找前拒绝，避免 malformed JSON 类型绕过或抛出非预期异常。

文字流程：`captured link manifest + RHS layout -> verify layout hash/root and axes -> match runtime shape/dtype/all-finite scope -> v4 shared-exponent scaling -> exact rational DAG/error replay -> source-bound but unauthenticated proof/reviewer claims -> production remains NOT_READY`。D11 定向入口测试 **4 passed**；D06 weighted-Schur 正反例所在文件 **7 passed**；这一轮没有添加测试函数。现有合成 snapshot 只验证 reader 的结构闭合，不证明真实 field header、binary dispatch、FTZ/DAZ 与各 primitive 的误差上界。生产布局、actual GPU/runtime proof bytes 和独立审阅仍缺；D04/D06 的同根 `C/A/f0` 外包、paired IDs、失败 authority 与依赖/coverage 收据也仍未提供。

### 2026-12-06 Astra 理论补充：D11 shared-exponent 输入缩放的尖锐界

令 encoded RHS 有 \(k\) 个 binary64 实分量。非零 RHS 以最大分量的 frexp 指数 \(e\) 作二进制缩放；若每分量按 RN-even 转换且运行时保持 gradual underflow，则至少一个最大分量精确落在 \([1/2,1)\)，其余分量若发生舍入只能落到 subnormal 区域，每项绝对误差不超过 \(2^{-1075}\)。因此
\[
\|\operatorname{RN}(2^{-e}x)-2^{-e}x\|_2\le\sqrt{k-1}\,2^{-1075},
\]
全零输入误差为零，且 \(e\le0\) 时所有缩放均可精确表示。该上界可达：\(x=(1,2^{-1074},\ldots,2^{-1074})\)、\(e=1\) 时最大分量精确变为 \(1/2\)，其余分量都在 tie-to-even 下舍入为零。现有 reader 使用整数有理数向上界，数值上更保守；本段给出可收紧的解析值，不改变已声明的总算术界，也不需要新增 synthetic test。

这个结论只闭合 v4 input-scaling 节点的数学误差，不认证实际 scalbn、gradual-underflow、layout/header 映射、shared-exponent encode/decode、输出 ABI、编译器重关联/FMA、DAG 与 device binary 一致性。任何 FTZ/DAZ 或不同舍入路径均使该前提失效，必须单独给覆盖所有 dispatch 的 runtime proof；production reviewer 仍须核查 source-bound RHS layout 和完整证明字节。

后续 D11 诊断将这一项单列为 k、e range、scaling mode、theoretical input error、encoded output error、dispatch proof、reviewer；D06 继续用一张同 root 的 (split,block_id,arm,t) 左连接表，列出 C/A/f0 外包、numeric-enclosure 来源、planned/complete/authenticated-failure/unresolved 分母和 dependency/coverage alpha。图文流为 immutable reference + same-root operands → paired IDs/failure ledger → outward numeric replay → dependence/coverage → learned-W vs same-budget SLSQP and degree-4 baseline；任一生产来源缺失即 NOT_COMPUTED/ABSTAIN。以上是理论审阅收口，不把 D04/D06/D11 从 NOT_READY/UNCERTIFIED 升级，physical_score=null，sealed data closed。

### 2026-12-06 测试代码瘦身：删除报告固定文案断言

从 Optimize/Wilson 现有诊断测试中删除 11 条只要求 README 包含固定英文短语的断言，涉及 D06 mass-union、matrix-free、meta-init 和 Wilson moment-pilot、GEVP、gap/overlap 报告。保留协议字段、数值外包、planned/valid/failed/abstained 分母、报告/图像存在性、source/artifact hashes、物理状态和 fail-closed 断言；诊断 README 与图不删除。本轮没有增加或运行测试，避免把可编辑说明文案当作数值合同。

### 2026-12-06 Astra 补充：D06 区间 C/A 与共同 f0 的有限断点外包

在现有共同-reference风险 reducer 之外，若每个同源切片只能给 \(a=C/A\in[a_-,a_+]\)、\(a_->0\)，并令同一时刻、所有 paired block/arm 共用 \(u=1/f_0(t)>0\)，则 \(q=au\) 落在 \([a_-u,a_+u]\)。对冻结 clipped loss \(\ell(q)=\min\{(q-1)^2,1\}\)，每个 \(u\) 上的精确下/上包分别是该 q 区间内的 \(\min\ell\) 和 \(\max\ell\)。随 \(u\) 变化仅在有限断点切换：端点经过 `q=1,2` 的 \(1/a_+,1/a_-,2/a_+,2/a_-\)，以及离 1 最远端切换点 \(2/(a_-+a_+)\)；合并所有 arm/block/time 断点后，每个开区间的加权目标是二次式，因此检查区间端点与域内驻点即可得到精确有理下界。两项配对 contrast 的逐点下包分别是 \(\min\ell_{SLSQP}-(10/9)\max\ell_{learned-W}\) 与 \(\min\ell_{degree4}-(10/9)\max\ell_{learned-W}\)；正分母取 learned-W 的 \(\min\ell\)。\(f_0(t)\) 是共享参考量，不是比较臂。认证失败仍用 `[1,1]`，未决仍保留并使比较弃权。允许各行在其同源外盒内独立变化只扩大可行集，因而保守；若这些比值/盒端点随 `f0` 的拟合或选择变化，必须把相应参数一并纳入 joint enclosure，否则弃权。

**区间 reducer 已实现。** `reference_box_shared_mean_envelopes` 现接受末轴为 `[lower,upper]` 的 shape `(planned_blocks, 3 arms, 4 times, 2)` binary64 q 外盒；输入语义是冻结 `f0_hat` 下由同源 `C/A` 区间形成的 q 盒，`f0_scale_bounds` 表示共同的 `f0_true/f0_hat` 区间。每个 joint source subdomain 必须单独调用；代码对每个时间坐标用精确 `Fraction` 断点扫描，域内检查二次驻点，再作向外 binary64 下舍入。interval route 强制 `block_ids` 与完整 planned ID 顺序相同、每个计划块唯一，并要求显式 arm-failure mask；失败臂按 `[1,1]` 进入分母。结构检查不认证失败来源，也不证明 q/C/A/f0 盒向外覆盖，调用者仍须由同一 source root 和数值 enclosure provenance 绑定这些前提。现有 `tests/test_optimize_d06_reference_f0_robust.py` 增加一个确定性共同驻点、失败分母与错序 ID 回归；本轮未运行测试。诊断表列 `root/split/block/arm/t | C/A source slice | q box | common f0 scale | active breakpoint/stationary point | contrast lower | planned/valid/failed/unresolved | coverage alpha | reviewer`；文字流为 `same-root C/A/f0 boxes -> ordered paired IDs and failure authority -> one shared f0 vector -> exact interval lower envelopes -> dependence/coverage -> learned-W vs SLSQP and degree-4 or ABSTAIN`。代码不生成生产 `C/A/f0` 盒、source/coverage receipt 或真实对照结果；D04/D06/D11 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`。

### 2026-12-06 Astra 补充：D11 声明域内任意 RHS 的 dispatch 分支统一界

“任意 RHS”只对 source-bound 的有限声明域成立：layout 固定 shape、axes、dtype、有限值条件及可表示的地址范围；runtime/compiler/ISA/configuration tuple 必须落入冻结的 dispatch 集合 \(\Sigma\)。对该域中每个可达分支 \(d\in\Sigma\)，分别证明输入编码误差 \(\delta_d\)、该分支完整 DAG 的 outward roundoff \(E_d\)、实际系数算子与 canonical 算子的偏差 \(\eta_d\)，以及 canonical 算子范数上界 \(M_d\ge\|T\|_2\)。对每个分支，source-bound 输入域给出 \(R_d\ge\sup_u\|u\|_2\)，编码误差满足 \(\|v_d-u\|_2\le\delta_d\)，故 \(\|v_d\|_2\le R_d+\delta_d\)。则目标参考算子的统一误差可取

\[
B_{\rm enc}=\max_{d\in\Sigma}\{E_d+\eta_d(R_d+\delta_d)\},\qquad
B_{\rm target}=\max_{d\in\Sigma}\{E_d+\eta_d(R_d+\delta_d)+M_d\delta_d\}.
\]

第一项比较编码输入上的实现与 canonical map；第二项还计入从精确声明输入到编码输入的方向误差。若输入已精确编码，\(\delta_d=0\)。每个 \(E_d\) 必须对该分支可达的整段 RHS 子域成立，递推覆盖 exact parent、rounded parent、pre-round intermediate、存储值和最终 decode；不可只对若干 RHS 样本求最大值。对 FMA 与 separate multiply-add、不同 reduction tree、complex division、向量宽度、溢出/下溢与 FTZ/DAZ 等分支，逐一给局部 primitive 界并按上述最大值合并。任何未枚举但可达的 branch、无法覆盖的舍入模式或声明范围内运算均使统一 claim 失败关闭。

同一 runtime proof 还要给出整数索引乘积/加法不溢出、allocation byte count、alignment、pointer span、layout 到实际 load/store 的映射；地址合同是定义输入究竟被谁读取的前提，不属于浮点误差项。诊断表列 dispatch tuple/predicate | reachable RHS subdomain | layout/address bounds | e_DAG | eta | M | R | delta | total enclosure | binary/runtime proof digest | reviewer；图文流为 source-bound RHS domain -> enumerate reachable dispatches -> per-branch range and primitive bounds -> max branch envelope -> operator/encoding bridge -> independent review or ABSTAIN。现有 schema 的字段 replay 或 proof hash 只证明字节绑定，不证明 branch 完备性及误差前提。此理论合同不补真实 binary、ISA、layout、FTZ/DAZ 或独立 review；D11 仍 NOT_READY/UNCERTIFIED，全幅 finite-binary64 v3 仍不在可声明范围内。无生产 snapshot 时不新增测试，只在接收真实 runtime package 后复用现有 overflow / fail-closed 测试覆盖一个 reachable-branch 和一个缺分支负例。


### 2026-12-06 独立理论复核与测试代码精简

`gpt-6.2-sol` 独立复核确认：learned-W 对同预算 SLSQP 和固定 degree-4 Chebyshev 的两项对比、D06 同根 `C/A/f0` 外包与 planned-ID/失败分母、bounded block-risk 覆盖账本，以及 D11 v7 有限声明域内的 dispatch/逐节点算术合同均已有明确公式和拒绝条件；剩余不是参数选择，而是生产源字节、solver-event authority、真实依赖/coverage 收据、实际 binary/runtime proof 与独立 review。数学边界不能替代这些来源。

按测试瘦身要求删除 `test_d04_mbb_source_map_binds_snapshot_reader_implementation`：该函数只将合成报告 builder 的两个私有路径映射与同一组固定路径字面量比较。保留同文件对 D04 immutable snapshot、protocol 篡改、封存 split、IDs 和配对 MBB 的 reader 行为覆盖；实际 draft snapshot 的 hash 重算仍由相邻测试承担。未运行测试。文字流程：`理论判据已定 -> 同源生产 operands/coverage/runtime receipts 缺失 -> 删除路径字面量 smoke -> 保留 reader、分母与拒绝路径`。

### 2026-12-06 测试代码边界复核

对照当前 D04/D06/D11 intake 合同与测试导入关系，PR #6 现有 Optimize 回归为 53 个模块、366 个 `test_*` 函数。它们分别覆盖 candidate-blind reference reader、同源 `C/A/f0` 数值盒和 paired failure ledger、bounded block-risk 与 SLSQP/degree-4 Chebyshev 比较、以及 D11 shared-exponent/rational-DAG/runtime-reader 的溢出、欠报和布局错绑拒绝。没有发现一组已被明确 no-go、同时又不覆盖当前 reader/helper 的独立测试族；按“数量多”整体删除会失去已冻结运行时合同的关键负控，因此本轮 Optimize 不删数值/reader 测试。

文字诊断：`D04 reference bytes -> D06 same-root operands + paired denominator + risk bounds -> D11 actual-layout/runtime contract -> source/reviewer receipts still missing`。此审计只用静态测试清单、导入搜索和现有合同；未运行测试。生产 `C/A/f0`、D04 reference、失败权威、依赖/coverage 收据及 D11 实际 dispatch/runtime proof 仍未到，Optimize 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

本轮用户指定的 `gpt-6.2-astra` 只读复核确认：D04/D06 同根区间、完整配对分母和失败弃权规则，以及 D11 v4 shared-exponent ABI 的逐 dispatch/逐节点算术与地址范围合同，当前 TODO 和 reader 已写全；没有新的理论条款，也没有可证明安全移除的活动测试族。实际代码已有 q 输入精确 `float64` 转换检查。下一位 agent 直接请求/接收 production root，重算 `C/A/f0` 外盒并绑定 solver-event authority、block-dependence/coverage receipt；D11 则要以真实 binary/layout/dispatch 证据重放统一界。缺失项按字段写 `NOT_COMPUTED`，保持 `NOT_READY/UNCERTIFIED`，不要增加合成面板或重复测试。

### 2026-12-06 当前 checkout 输入与本机加速器探针

只读清点发现 `data/wilson/lattice2025_16c32/` 仅有 `Q0.pt`、`Q2.pt`、`Q8.pt` 三个约 72 MB 的文件；已绑定的 public-config audit 将它们指向 LATTICE2025 `configs/16c32`，用于 Wilson link/D11 数值 smoke。它们不是 Optimize 的同源生产 `C/A/f0`、D04 candidate-blind reference、solver-event 或 paired-block 包，不能形成 Optimize 的 planned/valid 分母。当前本机探针中 `nvidia-smi` 不存在，`/dev/nvidia*`、`/dev/dri/*` 均未发现，系统 `python3` 未安装 `torch`；这是当前 checkout 主机和解释器的观察，不推断远端集群或其他 runtime 的状态。文字流程：`三个 public Wilson config files -> 仅支持既有 link/D11 局部诊断 -> Optimize production operands/reference/paired IDs 仍缺 -> 本机 CUDA/PyTorch probe 未就绪 -> 不外推远端资源状态 -> 保持 NOT_COMPUTED/NOT_READY`。本轮未加载 pickle、未触碰 sealed split、未运行测试或 GPU；后续只有取得同源 production root 和实际 runtime package 后，才按既有 receipt reader 补采，不新增 synthetic panel。

### 2026-12-06 mac mini 精确路径复核

经已登记的 mac mini SSH alias 只执行目录存在性检查：`/data/jinchen/ensembles/S16T16` 不存在（`test -d` 返回 false）。没有枚举父目录或读取其他位置。该精确路径未提供 D04 candidate-blind reference、同源三臂 `C/A/f0`、paired block IDs 或 D11 runtime package；此结果只覆盖单主机上的单一路径。诊断：`registered host reachable -> exact S16T16 root absent -> no production bytes or runtime receipt -> D04/D06/D11 remain NOT_READY/UNCERTIFIED`；`physical_score=null`、sealed inputs closed 不变。本轮未运行测试。

### 2026-12-06 D11 all-finite source-level contract 与 runtime-proof 分界复核

- [x] **source-level contract/schema 已实现。** `d11_runtime_arithmetic_contract.py` 的 v7 (`SCALED_RANGE_SCHEMA`) 把 RHS 域定义为固定 source-bound `shape/dtype/layout` 内的全部有限 binary64 分量（含 signed zero 和 subnormals），并固定共享 `frexp` 指数、逐分量 RN-even `scalbn`、渐进 underflow、FTZ/DAZ 关闭；输出保留为 `complex128 mantissa + int16 exponent`，普通 complex128 物化不属于 ABI，指数范围 `[-1073,1024]`。producer DAG 在 pair 序列化前将输出 mantissa 的零分量规范为 +0，consumer 原样保留 mantissa/exponent pair；L2 误差用实数零等价语义。snapshot reader 将完整 RHS layout digest 与 receipt、proof/review bytes 绑定，重算 DAG 的 exact-rational 节点误差和算子桥，`evidence_adapter.py` 已把该 reader 接入 D11 gate。旧 v3 full-range schema 仍因无 overflow-capable output ABI 而 fail-closed；当前 v7 规定的是固定 layout 下任意有限 RHS 值，不是任意 shape、未知设备或未经枚举的 dispatch。
**D11 runtime proof 状态（对应上方唯一开放的 v7 production-proof checklist，不是另一项任务）。** v7 reader 成功时只回报 `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF`；它不执行或认证共享指数缩放、不证明实际 binary/ISA 与 ordered DAG 一致，也不验证每节点局部舍入/范围前提、全部可达 FMA/reduction/FTZ 分支、地址 span 或 reviewer 身份。待 producer 提供实际编译 binary、field header/layout、dispatch 完备性、scaled output 序列化/consumer ABI、逐节点局部界与范围 bytes 后，由独立 reviewer 重放；缺任一分支/前提即 `ABSTAIN`。D11 production gate 继续 `NOT_READY/UNCERTIFIED`。

静态诊断流：`fixed field shape/layout + all finite encoded RHS -> v7 shared-exponent/mantissa-pair contract -> snapshot binds receipt/proof/review/layout -> exact rational replay -> RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF -> actual binary/dispatch/node proof + independent reviewer still required`。本轮只对照源码、gate 接线与既有测试用例；未运行测试、未伪造 runtime receipt，也未将 source-level 合同升级为生产认证。

### 2026-12-06 D11 本机 CPU 舍入探针与 runtime proof 扩展

执行一段只读 Python/NumPy/libm 探针（不是 pytest）：本机 arm64、CPython `3.13.12`、NumPy `2.5.1`；Python executable SHA-256 为 `adf39d061c306b4bd72ff4d96a8d475bccbcef12f432bcd2429fcfc5cef26284`，NumPy `_multiarray_umath` SHA-256 为 `e395777fe47fa90621752abf4bb8b83c50db2eb60ef95b9bd4b0f3b65ad3cf61`。`fegetround()` 返回 `0`（数值到 rounding enum 的解释依 ABI）；两个 midpoint 实测分别舍入为 `1` 与 `1+2^-51`。最小 subnormal 乘 2 得 `2^-1073`，最小 normal 除 2 得 `2^-1023`。系统 `libm.fma(1+2^-27,1-2^-27,-1)` 得 `-2^-54`，分步乘减得 `+0`。调用 [`scale_rhs_to_shared_binary_exponent`](d11_runtime_arithmetic_contract.py) 处理 `[DBL_MAX-0i, 2^-1074-2^-1074 i]` 得共享指数 `e=1024`；第二元素缩放后为 `(+0,-0)`，四个实分量的 mantissa-space outward L2 bound 为 `2^-1074`。这些值只记录本机单进程标量/libm/NumPy路径的实测行为，不证明生产 CPU kernel 或任何 GPU dispatch 实际使用同一指令、FP state 或 FMA/reduction 次序。

**source-level contract 的 runtime 边界补充。** 真正的 D11 runtime bundle 还须逐 worker 绑定执行时 FP control state，并证明 dispatch 期间不被修改；绑定实际加载的 binary、ISA、compiler flags、kernel/JIT 与动态库对象及有序指令 DAG；为每个可达 FMA/separate multiply-add、reduction tree、division、向量宽度/尾部 load-store、FTZ/DAZ 和 subnormal 分支提供节点范围与局部误差，再按 `e(v)=epsilon(v)+sum_p L(v,p)e(p)` 向外重放。当前 RHS layout reader 检查 shape、axes、dtype、stride 对齐与逻辑元素非重叠，但不含 base offset/allocation size，也不认证 pointer-width 地址可表示、向量尾部 padding/mask 或 input/output/workspace alias。外部 proof/review 应用无溢出的整数算术核对 `span = component_bytes + sum_i((shape_i-1)*stride_i)`、`base_offset + span <= allocation_bytes`、目标 pointer width 下所有地址加法，并说明别名次序。主机探针没有取得这些 producer/binary/runtime/reviewer bytes，因此只关闭了“本机几项 arithmetic primitive 到底如何取整”的局部事实，不减少 D11 生产 gate 的未决项。

诊断流：`host Python/libm probe -> observed RN/subnormal/FMA/scaling values -> no production-kernel attestation -> require actual loaded dispatch + per-worker FP state + address-span/alias proof + independent replay`。本轮未新增或运行测试。D04 reference、同源生产 `C/A/f0`、完整配对 IDs、失败权威、依赖/coverage 收据和 D11 production runtime proof 仍未到；D04/D06/D11 继续 `NOT_READY/UNCERTIFIED`、`physical_score=null`，sealed inputs closed。

### 2026-12-06 固定 LATTICE2025 快照：D11 公开配置候选边界

和 Wilson source audit 共用的只读上游清单发现，固定 commit [`032520642d25c3570300168ee6312823b8934550`](https://github.com/simon-pfahler/LATTICE2025/tree/032520642d25c3570300168ee6312823b8934550/configs/16c32) 中还公开有 `configs/16c32/Q4.pt`（75,498,627 bytes），但当前 `data/wilson/lattice2025_16c32/` 副本只有 Q0/Q2/Q8。Q4 可作为未来有针对性的公开 gauge-link replay 候选；它不是同 `RunSpec` 绑定的 D11 producer/root/runtime bundle，也没有 canonical kernel/source map、全输入 outward error receipt、设备 dispatch 记录或独立 review。当前不下载该约 72 MiB 文件：增加一个拓扑选样本不会关闭这些门槛，也不构成 D04 reference 或 D06 paired-score 分母。

文字流程：`pinned public Q4 link candidate -> source/sample only -> no RunSpec-bound operator + binary/layout/dispatch/error receipt -> D11 remains NOT_READY`。没有读取 sealed inputs 或运行测试；Optimize 现有 comparison、bounded block-risk estimand 与生产状态不变。

### 2026-12-07 `N_t=16` Wilson gauge metadata lead for D11

[Doi et al., hep-lat/0311015](https://arxiv.org/abs/hep-lat/0311015) 报告 quenched SU(3)、标准 Wilson gauge action、`beta=6.0`、`16^3×N_t`（含 `N_t=16`）及每个几何 100 个 gauge configurations，可作为未来 D11 source locator 的 metadata lead。文章全文对 `archive`、`http`、`available`、`qcd.nersc` 无命中，未给 raw links、ordered IDs、checksums 或 layout/dispatch provenance；故当前没有可绑定 `RunSpec` 的 raw root。即使取得 links，也须逐项核验 SU(3)、canonical operator/kernel、field layout、真实 binary dispatch、全域 outward error 和独立 review。该论文不提供 D04 candidate-blind `kappa=.14` E-reference、D06 同源 `C/A/f0` 与 paired IDs，也不进入任何 Optimize denominator。

文字流程：`exact gauge metadata -> no raw link package/RunSpec -> no canonical D11 dispatch proof -> D11 NOT_READY; D04/D06 inputs unaffected`。这是来源目录更新，不改变 D04/D06/D11 的 `NOT_READY/UNCERTIFIED`、`physical_score=null` 或 sealed-input 状态；未下载数据、未运行测试。

### 2026-12-06 `hep-lat/0506031` 文献 locator screen 收口

对 [Boucaud et al. 原文 PDF](https://arxiv.org/pdf/hep-lat/0506031) 的抽取全文检索 `available`、`http`、`NERSC` 均无命中。其 `16^4, beta=6.0` quenched Wilson 1000-config run 仍是几何/作用量相近的 metadata lead；此次结果只说明论文正文没有给出 raw-data locator，不说明其它 supplement、作者仓库或外部 archive 不存在。

不要重复同一 PDF 的全文搜索。只有得到可核验 archive/repository URI 与 manifest，才继续检查许可、ordered IDs、link layout/hash，并判断能否在该 immutable root 上重算 candidate-blind `kappa=0.14` PP/A4P reference 及三臂 `C/A/f0`。原文没有 D04 reference、paired `C/A/f0`、solver-event authority、numeric-enclosure provenance、dependency/coverage receipt 或 D11 binary/runtime proof；1000 个配置也不进入 D04/D06 planned denominator。文字流：`paper metadata -> no in-article locator -> no immutable root -> no same-root D04/D06 operands or D11 dispatch proof -> NOT_READY/UNCERTIFIED`。未下载数据、未运行测试或碰 sealed inputs；bounded block-risk 与 SLSQP/degree-4 comparator 冻结不变。

### 2026-12-07 DOE Data Explorer source screen

对 DOE Data Explorer 当前公开索引提交 `S16T16`、`16^3x16 beta 6.0 Wilson gauge` 与 `OSU-Q60a` 查询均返回 0 条；`lattice QCD` 返回 C103 nucleon-correlation 数据和 OSTI Semantic Thesaurus 两条，不含同源 candidate-blind D04 reference、paired D06 `C/A/f0` 或 D11 raw-link/runtime package。此结论只限该 catalog 的已索引记录。文字流：`public catalog exact queries -> 0 target records -> no RunSpec-bound root or paired operands -> D04/D06/D11 inputs unchanged`。不新增生产分母，Optimize 仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed。查询页：[S16T16](https://www.osti.gov/dataexplorer/search/semantic:S16T16/product-type:Dataset)、[几何/action](https://www.osti.gov/dataexplorer/search/semantic:16^3x16%20beta%206.0%20Wilson%20gauge/product-type:Dataset)、[OSU-Q60a](https://www.osti.gov/dataexplorer/search/semantic:OSU-Q60a/product-type:Dataset)。

### 2026-12-07 D11 本机 CPU 算术探针复现

在当前 arm64 / CPython `3.13.12` / NumPy `2.5.1` 环境重新运行一次性只读探针，复现 `d11_runtime_arithmetic_contract.py::scale_rhs_to_shared_binary_exponent` 的局部行为：`fegetround()=0`；binary64 ties-to-even 两个中点分别得到 `0x1.0000000000000p+0` 与 `0x1.0000000000002p+0`；最小 subnormal 乘 2 得 `0x0.0000000000002p-1022`，最小 normal 除 2 得 `0x0.8000000000000p-1022`；`fma(1+2^-27,1-2^-27,-1)=-2^-54`，分步乘减为 `+0`。对 `[DBL_MAX-0i, 2^-1074-2^-1074 i]` 做共享指数缩放，得到 `e=1024`、小分量 `(+0,-0)`，mantissa-space outward bound 精确为 `2^-1074`。

| 诊断阶段 | 结果 | 证据边界 |
|---|---|---|
| 本机标量舍入/次正规行为 | 上述 probe 值复现 | 当前进程的 Python/libm/NumPy 路径 |
| source-level v7 DAG 回放 | 仍可重算 | 有理算术重放不证明硬件执行了同一 DAG |
| 生产 CPU/GPU dispatch、地址 span/alias、所有 worker FP state | `NOT_OBTAINED` | 仍需真实 binary/ISA/launch/layout/runtime bytes 与独立 reviewer |

文字诊断：`host primitive replay → observed values → no production dispatch attestation → full v7 runtime bundle + per-node outward proof + independent review`。这是本机事实复现，不升级为 runtime arithmetic proof；D04 immutable E/reference、D06 同源三臂 `C/A/f0` 与 paired IDs/失败 authority/依赖覆盖收据，以及 D11 真实 dispatch proof 仍未取得。2689–2691 三个生产收件项保留未勾选，状态仍 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；本次未新增测试或合成数据。

### 2026-12-07 D11 receipt 与输出/layout/review 版本号对照

核对 `d11_runtime_arithmetic_contract.py` 后，统一跨接手说明中容易混淆的版本号。版本号属于不同 schema 层，不能互换：

| 层 | 源码中的 schema ID | 作用 |
|---|---|---|
| Runtime arithmetic receipt | `optimize-d11-runtime-arithmetic-receipt-v7` | 固定声明域内有限 RHS 的 shared-exponent 算术收据 |
| Scaled output representation | `optimize-d11-scaled-output-representation-v3` | `complex128 mantissa + int16 exponent` 成对输出语义 |
| RHS layout | `optimize-d11-runtime-rhs-layout-v2` | source-bound shape、axes、dtype 与地址布局声明 |
| Proof bytes | `optimize-d11-runtime-proof-bytes-v1` | 绑定 producer 的 binary/runtime proof 材料 |
| Review | `optimize-d11-runtime-review-v2` | 绑定需独立重放的 proof scope 与审阅声明 |

因此“v7”指 receipt schema，不是 output ABI 版本；“v3”指 scaled-output representation，而不是旧 full-range receipt（后者是 receipt v3，且没有 overflow-capable pair 输出）；`v2` layout/review 也各自有独立 schema。接手者应将整组 schema IDs、source hashes 和同一 dispatch tuple 写入一个 runtime manifest。这个文字校正不改变现有 reader：它仍只会返回 `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF`，没有 actual binary/ISA、dispatch 完备性、worker FP-state、地址范围/alias、逐节点 runtime enclosure 或独立 reviewer bytes。D11 及 D04/D06 状态保持 `NOT_READY/UNCERTIFIED`，`physical_score=null`，sealed inputs closed；本轮只核对常量，无新增测试。

### 2026-12-07 当前 D04/D06/D11 入口 CPU 回归

运行当前 intake 主链相关的 7 个测试模块：`test_optimize_evidence_adapter.py`、`test_optimize_d04_raw_reference.py`、`test_optimize_d06_bounded_block_risk.py`、`test_optimize_d06_failure_penalty.py`、`test_optimize_d11_operator_contract_audit.py`、`test_optimize_d11_matrix_free_clenshaw_rounding.py`、`test_optimize_d11_clenshaw_rounding_bound.py`；结果 `93 passed`。这是 CPU/合成 reader 与数学合同回归，不是 production 收件、GPU/runtime 或物理性能结果。

文字诊断：`D04 immutable reference reader -> D06 same-root bounded block risk / failure denominator -> D11 fixed-domain arithmetic and operator reader -> 93 regression checks pass -> production source, dependency/coverage receipts, real dispatch/runtime proof and independent review remain NOT_COMPUTED`。本次没有发现需要继续删除的停用测试组；按前述边界只保留当前 reader、算法和 fail-closed 回归。D04/D06/D11 仍为 `NOT_READY/UNCERTIFIED`、`physical_score=null`、sealed inputs closed；不把通过测试升级为 production approval。

随后运行 7 个直接覆盖用户冻结的双 comparator 与训练/成本路径的模块：`test_optimize_bounded_block_risk_iut.py`、`test_optimize_chebyshev_baseline.py`、`test_optimize_local_learned_smear_training.py`、`test_optimize_local_learned_smear.py`、`test_optimize_paired_cost_accounting.py`、`test_optimize_d06_reference_f0_union.py`、`test_optimize_d06_reference_f0_robust.py`；结果 `91 passed`。bounded-risk IUT 同时枚举 `same_budget_slsqp` 与 `degree4_chebyshev`，Chebyshev module 的 constrained baseline 求解也返回 `SLSQP_SUCCESS`；成本 reader 同时核对 learned-W、SLSQP 与 fixed degree-4 三个 arm。两组共 14 个所选模块 `184 passed`。

文字诊断：`learned-W -> paired same-budget SLSQP + fixed degree-4 Chebyshev -> common block-risk / reference-f0 bounds + paired-cost ledger -> 91 CPU checks pass -> synthetic/contract evidence only; production training, same-root C/A/f0 and hardware timings remain NOT_COMPUTED`。这确认比较接口与测试覆盖存在，不给出真实训练胜负或论文级优势结论。

### 2026-12-07 D04/D06 三臂与 D11 精确算术的固定种子端到端演练

执行 `tasks/optimize_gaussian/synthetic_pipeline_e2e_20261207_v1/run_pipeline.py`。D04 使用现有 `_capture` 合成 fixture（seed `20261126`）并从 immutable snapshot 重放 PP-even/A4P-odd 六变体拟合；240 个配置、6/6 fit variant 有效，主 `tmin=3,nstates=2` 参考质量为 `0.32000561595046123`（格点单位的 synthetic 拟合参数，不是物理质量）。D06 沿用相同 240 个计划 ID，seed=`2026120702` 生成三臂、`t=(2,3,4,5)` 的 `q[b,arm,t]`；bounded block-risk 使用冻结的 `ell=min((q−1)^2,1)`，每个宏块对四时间点先求均值，失败 arm 的整个块记为 1。一个 SLSQP 失败仍保留：宏块 denominator `planned/valid/failed/abstained=240/240/0/0`；arm-run denominator `720/719/1/0`。合成 iid panel 的均值风险为 W `0.12311`、SLSQP `0.56441`、degree-4 Chebyshev `0.72200`，reader/reducer 返回 `PASS_BOTH_EFFECT_THRESHOLDS`；结果只说明已编码的合成数值能走通比较链，不是生产风险结论。

同一 D06 输入另用两段共同 `f0` box `[0.98,1.02]^4` 与 `[0.99,1.01]^4` 调用 union-box reducer。重放给出 W 分母下界 `0.10524`，SLSQP 与 degree-4 contrast lower 分别 `0.39739`、`0.54475`；这两个 box 的联合覆盖是 caller assertion，不由本轮数据建立。完整 synthetic paired cost ledger 对三臂各列 240 个 ID，并保留一个 SLSQP failed receipt；结构状态 `COST_LEDGER_COMPLETE`，mock cost ratios 相对 W 为 SLSQP `1.4118`、Chebyshev `2.1176`。秒数标记为 synthetic accounting fixture，不能解释为实测性能。

另运行现有同预算 operator-mimic synthetic CPU diagnostic，三个预定对照为 learned-W/local sigmoid、same-budget global SLSQP、固定 degree-4 Chebyshev；训练/heldout 个数 `12/64`，两优化 arm 的共同 callback ceiling 为 160（objective+gradient 计数），heldout 均值损失依次为 `2.96e−11`、`7.83e−4`、`6.31e−2`。这里 teacher 是 in-family spatially varying operator，局部模型自由度不同于全局 filter；它是 expressivity 诊断，目标函数不是 D06 QCD 风险，不可与上段 risk 数值混用。所有臂、calls、heldout draws 与分母在子目录中留档。

D11 复用现有 exact-arithmetic receipt fixture，验证完整 DAG 有理递推 `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF`、误差上界 `31/1000`；将 output node 改为非法类型后，reader 以 `ABSTAIN_RUNTIME_CONTRACT` 关闭。文字流：`synthetic exact receipt -> canonical DAG hash -> rational node/error replay -> malformed output negative -> abstain`。fixture 里的 binary/dispatch/hash、FP flags、layout 与 proof bytes 都是声明值，不是实机观察，也没有独立 reviewer。

![Optimize paired risk and common-f0 boxes](synthetic_pipeline_e2e_20261207_v1/paired_risk_and_f0.png)

|验收项|本轮状态|依据/仍缺内容|
|---|---|---|
|D04/D06 strict reader、共同 IDs、三臂风险/失败分母、共同 f0 reducer 与 paired-cost schema|**SYNTHETIC_PIPELINE_ONLY**|新增目录含原始 fixture、source/artifact hashes、seed、所有 reducer 输出及诊断图；f0 box coverage 与依赖独立性是显式假设|
|learned-W / 同预算 SLSQP / degree-4 强基线对照|**SYNTHETIC_PIPELINE_ONLY**|operator-mimic 子目录实际运行三臂与同预算优化器，但目标是 synthetic in-family teacher；不替代已冻结的生产 D04/D06 estimator|
|同源生产 C/A/f0 外包盒、solver-event、配对 block IDs 与失败授权、数值 enclosure provenance|**PRODUCTION_INPUT_REQUIRED**|没有同一受信生产 root 的 operands、RunSpec、真实拟合/solver events 或数值外包凭证|
|适用于真实三臂分数的依赖/coverage 定理与偏差预算|**PRODUCTION_INPUT_REQUIRED**|synthetic iid generation/reader 的 `gamma=1, TV=0` 是构造条件，未证明实际链或实际分数的抽样律|
|D11 实际 binary、dispatch、field/layout、FP state、逐节点误差 proof 与独立审阅|**PRODUCTION_INPUT_REQUIRED**|目前只有纯 Python/rational replay；缺真实编译/执行、完整 source bytes、all-input runtime evidence 和外审|

bounded block-risk 仍是与原 D04/D06 score estimand 分开的 estimand；两条冻结比较均保留，Chebyshev 作为 degree-4 fixed strong baseline，不改变 `r_star=10/9`。所有生产项保持打开，`physical_score=null`，Optimize 仍 `NOT_READY/UNCERTIFIED`。

本轮定向回归将 Optimize 的 `test_optimize_d04_raw_reference.py`、`test_optimize_d06_bounded_block_risk.py`、`test_optimize_d06_failure_penalty.py`、`test_optimize_d11_operator_contract_audit.py` 与 Wilson 两个 reader/producer 模块一并运行，结果 `91 passed in 113.85s`；这不是全套 Optimize 测试或生产验证。Optimize synthetic pipeline 的 fresh temporary-output replay 与 source/input/artifact hash 核对均通过；PR6 `git diff --check` 通过。


### 2026-12-07 WHOT-QCD S16T16 source screen: shared Optimize/Wilson lead

The [source-screen report](public_whotqcd_s16t16_lead_20261207_v1/README.md) records the additional public lead and its source hashes. The read-only screen is `COMPLETE` for the paper, YITP slides, and current JLDG index. It identifies one related SU(3) standard-plaquette beta=6.0, `16^3x16` metadata candidate; the slide's `350k` is not a raw-file count, solver denominator, effective sample size, or planned D04/D06 population. The current JLDG page lists seven full-QCD families and no matching quenched pure-gauge package; this is limited to that page. No raw link package or immutable RunSpec root was found.

For Optimize, this lead supplies neither the candidate-blind D04 `kappa=0.14` PP-even/A4P-odd reference nor same-root three-arm `C/A/f0` enclosures, solver-event authority, paired block IDs, failure authority, numeric-enclosure provenance, or dependency/coverage receipt. It also does not provide a D11 execution package, actual binary/dispatch/layout/FP-state evidence, per-node enclosure provenance, or independent review. No Optimize production member was counted; the `350k` remains metadata only.

Text flow: `one related public S16T16 metadata candidate -> no raw links/IDs/RunSpec -> no D04 reference or D06 paired operands/events/coverage -> no D11 source/runtime package -> source intake 1/0/0/1 -> D04/D06/D11 remain PRODUCTION_INPUT_REQUIRED`. Existing fixed-seed D04/D06 three-arm and D11 rational-replay exercise remains `SYNTHETIC_PIPELINE_ONLY`; the bounded block-risk estimand and learned-W vs same-budget SLSQP vs degree-4 Chebyshev comparison are unchanged. `physical_score=null`, `NOT_READY/UNCERTIFIED`, sealed inputs closed.
