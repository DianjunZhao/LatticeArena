# Adaptive exact support cuts for the finite-T Creutz stencil

本报告是 deterministic CPU-only 合成几何诊断，不读取 Wilson loop、生产 source package 或 sealed data。它只验证给定有理几何输入下的外包络算法与成本；C 仍是有限-T Creutz lane，F 仍是独立的基态静态力 lane，两者保持 `NOT_READY/UNCERTIFIED`，`physical_score=null`。

夹具固定 `Q=I/10000`（shape matrix，不是 covariance）、`δ∈[-3/100,3/100]^4`、`sum(δ)=3/200` 以及 exact feasible witness `(3/800,...,3/800)`。signed stencil 为 `c=(+1,−1,−1,+1)`。闭式交集参考是 `[-sqrt(7)/200,+sqrt(7)/200]`；实现用有理端点平方与 `7/40000` 比较，精确验证参考区间包含于最终 outer interval。

自适应轮次从固定三方向 `{c,a+c,a−c}` 开始，枚举当前 exact outer polytope 在最小/最大目标值上的所有顶点，再计算每个极值面的有理质心。若质心在椭球外，对正定/在 range 的点用 `Q⁻¹(δ−μ)` 生成严格分离方向；若点在奇异 `Q` 的 range 外，则从精确 null space 找到零椭球支持半径的分离方向。每个 cut 用 `isqrt` dyadic upper bracket 包住 `sqrt(vᵀQv)`，因此继续是 outward halfspace。若有 exact feasible witness，则沿 witness 到质心作有理二分，只保留精确检查过的椭球内点，形成 inner objective bound。

在本夹具上，adaptive 在 3 次 exact LP solve 后以 7 个方向达到 gap tolerance；最终最大 inner/outer gap 为 9.02e-14。active-set basis 数为 10,626，相比固定三方向的 1,820 和手选九方向的 20,475。端点余量相对三方向基线缩小约 6.16e+08 倍。图右的 basis 组合数是确定性算术工作量 proxy，不是 wall-clock benchmark。

![自适应 support cuts 的区间、迭代 gap 与枚举成本](adaptive_support_refinement.png)

数据流：`合成 Q/box/slab/witness -> exact objective-face vertices -> face centroid -> 有理外切 + exact witness line search -> exact outer/inner intervals 与枚举成本 -> source/coverage gate 外置`。这一收紧只适用于该合成几何，不能推出生产 contamination、source identity、joint coverage、direction coverage 或物理力误差；真实 producer 仍须绑定不可变source 与 normalization、四格排序、shape/covariance 语义、同时覆盖/alpha ledger 及独立审阅。
