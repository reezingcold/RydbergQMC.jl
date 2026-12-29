# 二阶 Rényi 纠缠熵

[English](entropy_en.md) · [可运行的八格点示例](../examples/entropy.jl)

在项目目录下用 `julia --project=. -t 4` 启动 Julia。已有 `SSEModel` 时，一次调用 `renyi2_entropy(model)` 即可计算前半链的零温二阶 Rényi 熵。返回值是命名元组，熵以自然对数计算，单位为 nat。

```julia
using RydbergQMC

model = SSEModel(rydberg_chain_obc(8, 1.2^6); Ω=1., δ=1.5, ϵ=0.01)
r = renyi2_entropy(model; A=1:4, profile=true, seed=17)
@show r.S2 r.stderr r.purity r.status
@show r.diagnostics.K r.diagnostics.trips
for row in r.curve
    @show row.l row.S2 row.stderr
end
```

- `A=4` 与 `A=1:4` 都取前四个格点。单独测量第 4 个格点用 `A=[4]`。可指定不连续区域，例如 `A=[1,3,5]`。
- `profile=true` 按给出的格点顺序累积。上例的 `r.curve[1]` 是空集，`r.curve[5]` 是整个请求区域。默认 `profile=false` 时只返回目标切分，`r.curve === nothing`。
- `K` 是投影态 `(S I − H)^K|+⟩` 的幂，S 为 `model.shift`。它是一个端点算符串的全长，也是双副本算法中每条臂的长度。四臂合计用 4K 个算符。K 必须为正偶数，默认值 `2ceil(Int,12model.shift)` 沿用周期链基准。可用 `renyi2_entropy(model, K, A)` 显式指定。请增大 K 检查投影收敛性。
- 开链保持 `periodic=false`。周期链需先在相互作用矩阵中包含跨边界耦合，再设置 `periodic=true` 启用平移对称性。代码会检查矩阵。一般子集需要重新排列格点时，副本采样会关闭不再适用的平移更新。

## 四种方法

| method | 用途 | 采样成本 |
|---|---|---|
| `:dynamic` | 默认动态长度 SWAP，在一条链中改变切分位置 | 所有前缀共享一批轨迹。默认在 N ≤ 64 时联合抽取四臂的排列和允许的平移，可用 `enhanced=false` 切到基础版 |
| `:swap` | 固定 SWAP + ratio trick | 每个长度独立采样，逐个累积配分函数比值 |
| `:equilibrium` | Equilibrium Increment | 每个目标切分独立采样多个窗口，默认 `ceil(Int,sqrt(l))` 个。可设置 `windows`，或用 `reweight=:wham` 联合估计各窗口 |
| `:endpoint` | 自由投影端点的四链交叉估计 | 所有前缀复用端点，至少 4 条独立链，至少 5 条才能给出删链标准误 |

```julia
K = 600
for method in (:dynamic, :swap, :equilibrium, :endpoint)
    x = renyi2_entropy(model, K, 4; method, runs=8, warmup=1000, keep=4000, seed=71)
    @show method x.S2 x.stderr x.status
end
```

上面是短示例。正式运行默认使用 8 条链，每条热化 8,000 轮、保留 48,000 轮。平衡增量法每个窗口默认保留 12,000 轮。这些轮数按每个扇区或每个窗口分别计算。默认自动利用 Julia 启动的线程。设置 `threaded=false` 可串行运行。显式指定整数 `seed` 时，每条链的随机数流与线程分配无关。

`stderr` 来自按独立链删除的 jackknife，不包含有限投影和热化引起的偏差。动态法可以检查 `diagnostics.trips` 中各链往返空集和最大采样长度的次数。平衡增量法的 `diagnostics.cuts` 给出各切分的窗口数和最小重加权有效样本比例，该比例没有校正时间自相关。端点法、增强动态法和平衡增量法使用 64 位掩码，支持 N ≤ 64。更大系统可使用基础动态法或固定 SWAP。

## 复用已有端点样本

如果已有多条独立链的自由端点，直接调用 `renyi2_entropy(chains, N, A)`。每条链是一个样本集合，每个样本是长度为 N 的二进制占据向量，或以最低位表示格点 1 的整数。下面是一个可直接验证的例子。

```julia
chains = [[Bool[0,0], Bool[1,1]] for _ in 1:6]
s = renyi2_entropy(chains, 2, 1)
@assert s.S2 ≈ log(2)
```

真实数据要求各链独立、模型和 K 一致。可以将 `copy(c.initial)` 和 `state_at(c, K)` 都存入同一条链，不能把同一条链的两个端点当作两条独立链。端点频率与投影态振幅成正比。中间切片、有限温度构型和已经平均的激发数不能用于该估计。没有模型时，调用方需要确认对称性才可设置 `periodic=true` 或 `reflect=true`。其余三种算法均需从模型重新采样。

`status=:no_overlap` 表示端点样本重叠不足，`:no_error_estimate` 表示无法估计误差，`:weak_signal` 表示信号未超过两倍标准误，`:outside_physical_range` 表示统计估计落在物理范围之外。结果保留原始估计，没有把负值截为零。
