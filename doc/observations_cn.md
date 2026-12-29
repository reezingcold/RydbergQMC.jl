# 从一次测量到误差条 · RydbergQMC.jl 的 `observe` 接口

[English](observations_en.md) · [完整 Julia 脚本](../examples/observations.jl) · [一维链与多线程](example_cn.md) · [函数参考](functions_cn.md#sample)

**第 3 和第 4 个原子同时激发的概率只有 1.86%，为什么它们的连通关联是负的？** 在这条七格点开链的零温投影样本中，两个格点各自激发的概率约为 60.69% 和 11.33%。如果它们彼此独立，同时激发的概率应约为 6.88%。实际值比这个基准低了约 5.02 个百分点。

下面用同一组样本算出这三个数和它们的不确定度，再比较有限温度和零温投影的结果。想直接上手可看[最短示例](#start)，决定是否保留样本可看[输出选择](#outputs)，分析已有数据可跳到[关联误差](#connected)和[分块诊断](#blocking)。

![七格点开链的有限温度与投影中点激发概率，以及投影中点的连通关联矩阵](figures/observations.svg)

左图的误差棒表示一个分块标准误。右图中，蓝色代表负关联，橙色代表正关联。对角元是单个格点占据的方差。图中投影串长为 `M=256`，下文会[检查有限投影长度的影响](#projection)。

<a id="start"></a>

## 1. 运行完整示例，或先试一次测量

在含有 `Project.toml` 的项目根目录执行以下命令。第一条只打印结果。第二条还会保存表格和图像。只需运行其中一条。

```sh
julia --project=. examples/observations.jl
julia --project=. examples/observations.jl --csv --plot
```

示例只依赖本地项目和 Julia 标准库。`--csv` 和 `--plot` 可分别使用。输出在 `results/observations/`，重复运行会覆盖对应的同名文件。

| 文件 | 内容 |
|---|---|
| `sites.csv` | 14 行数据，两个系综各 7 行。每个格点都有 `mean`、`std`、`stderr`、`tau_int`、`ess`。 |
| `pairs.csv` | 49 行数据，包含每个有序格点对的投影中点二阶矩、连通关联及各自的标准误。 |
| `observations.svg` | 本页开头的图，可用浏览器查看。 |

**逐步运行**时，在项目根目录启动 `julia --project=. -t 4`，依次执行本文的 Julia 代码块。先只测第 4 个格点。

```julia
using RydbergQMC, Random, LinearAlgebra

L = 7
lat = rydberg_chain_obc(L, 1.2^6)
model = SSEModel(lat; Ω=1.0, δ=0.8, ϵ=0.01)
β = 2.0
pT = (M=128, warmup=512, Niter=4096, thin=1)
p0 = (M=256, warmup=512, Niter=4096, thin=1)
b = 64
seed = 2026

site4 = zero_temperature_sse(model, p0, c -> n_i(c, 4);
                             rng=Xoshiro(seed + 1), output=:stats, blocksize=b)
@show site4.mean site4.std site4.stderr site4.tau_int site4.ess
```

以 $\Omega=1$ 为能量单位，晶格间距为 1，所有格点对保留 $V_{ij}=1.2^6/|i-j|^6$。格点编号从 1 开始。示例用 Julia 1.13.0、固定种子跑出下表。不同 Julia 版本或随机数流可能给出不同的末位数字或轨迹。

| 读取方式 | 示例值 | 怎么解释 |
|---|---:|---|
| `site4.mean` | 0.11328 | 第 4 个格点的激发概率估计。 |
| `site4.std` | 0.31697 | 单次测量为 0 或 1，这一列描述它的波动。 |
| `site4.stderr` | 0.01934 | 估计均值的不确定度。图中用它画误差棒。 |
| `site4.tau_int` | 7.628 | 积分自相关时间，单位为保留样本间隔。 |
| `site4.ess` | 268.5 | 按当前块长估计，4,096 次相关测量约相当于 269 次独立测量。 |

因此这一轮可以报告 $\langle n_4\rangle=0.1133\pm0.0193$，并注明 `M=256`、块长 64。这个误差只包括抽样误差。

<a id="outputs"></a>

## 2. 决定测什么，以及要留下哪些数据

`observe` 是每次保留样本时调用的函数。它接收当前组态 `c::Cell`，可返回实数、实数向量、实数矩阵，或由它们组成的嵌套 `NamedTuple`。读取组态时请保持其内容不变。热化期间不会调用回调。第一条保留记录决定输出形状，此后每条记录的维度、字段名和顺序都要相同。下表用 `N=params.Niter` 表示保留次数。

| 传入的 `observe` | 一次测量 | 默认返回值的尺寸 |
|---|---|---|
| `n` 或 `density` | 全链平均激发密度 | `(N,)` |
| `c -> n_i(c, 4)` | 第 4 个格点的占据 | `(N,)` |
| `n_i` | 全部格点的占据 | `(N, L)` |
| `c -> n_in_j(c, 3, 4)` | 两点占据乘积 | `(N,)` |
| `n_in_j` | 所有占据乘积，包含对角元 | `(N, L, L)` |
| `occupation_observables` | 同一时间片的密度、局域占据和乘积矩阵 | `.n`、`.n_i`、`.n_in_j` 分别按上述尺寸保存 |
| `(density, boundary_energy)` | 两个标量回调，限投影链 | `(N, 2)` |

`n(c)` 是激发比例。字段 `c.n` 是算符计数，分别用 `expansion_order(c)` 和 `site_identity_count(c)` 读取更清楚。热系综的内置占据测量取 `p=0`，零温投影取 `p=c.M÷2`。若要别的时间片，用 `state_at(c,p)`。

把 `output` 和 `blocksize` 写在调用的分号后。`params` 里的 `warmup` 是丢弃的扫描数，`thin` 是每次记录前推进的扫描数，总轮数为 `warmup + thin*Niter`。

| 目标 | 参数 | 结果 `r` |
|---|---|---|
| 画时间序列、以后重新分块 | `output=:samples`，默认 | `Float64` 样本数组，第一维是时间。命名元组逐字段保存。 |
| 只需均值、波动和误差条 | `output=:stats` | `r.mean`、`r.std`、`r.stderr`、`r.tau_int`、`r.ess` 都保留单次观测的结构。 |
| 还要做非线性误差传播或诊断 | `output=:both` | 同一条链的 `r.samples` 和 `r.stats`。每次测量只调用一次回调。 |

加上 `return_info=true` 后，所选结果统一放进 `r.data`。例如 `:both` 下用 `r.data.stats.mean`。`r.sweeps`、`r.peak_count` 和 `r.near_cutoff` 在外层。

<a id="finite"></a>

## 3. 有限温度下同时测能量和占据

将展开阶数和内置观测量合并成一个命名元组。`output=:stats` 在每轮更新累计量，只保留当前块和以往各块的统计信息。

```julia
thermal = finite_temperature_sse(model, β, pT,
    c -> merge((order=expansion_order(c),), occupation_observables(c));
    rng=Xoshiro(seed), output=:stats, blocksize=b,
    return_info=true, cutoff=:error)

t = thermal.data
@show thermal.sweeps thermal.peak_count thermal.near_cutoff
@show t.mean.n t.std.n t.stderr.n t.tau_int.n t.ess.n
@show t.mean.n_i t.stderr.n_i
ET = finite_energy(model, β, t.mean.order)
@show ET t.stderr.order / β exact_energy(lat, model.Ω, model.δ; β)
```

这次共扫描 4,608 轮。热化后的峰值展开阶数为 77，低于容量 128 的 95% 警戒线。`cutoff=:error` 在达到警戒线时会报错。此时应增大 `pT.M` 并复算。

热能是平均展开阶数的线性函数 $E_\beta=S-\langle n_{\rm op}\rangle/\beta$，其中 $S$ 为 `model.shift`。总能量标准误为 `t.stderr.order / β`。这次得到 $-3.76986\pm0.05173$，同一逆温下的精确对角化结果为 $-3.75286$。平均密度是 $0.39966\pm0.00411$。

<a id="projector"></a>

## 4. 零温下用一个回调返回标量、向量和矩阵

零温时 `p0.M` 是完整投影串长，取正偶数。这里左右各作用 128 个算符。`occupation_observables(c)` 只重建一次中点占据，乘积矩阵按需读取同一个向量。`:both` 会保存每一行的数值，下一轮复用缓存不会改写已存的记录。

```julia
observe = c -> merge((m=site_identity_count(c),), occupation_observables(c))
ground = zero_temperature_sse(model, p0, observe;
    rng=Xoshiro(seed + 1), output=:both, blocksize=b)
x, s = ground.samples, ground.stats
@show keys(x) size(x.m) size(x.n_i) size(x.n_in_j)
@show x.n_i[1, :] x.n_in_j[1, 3, 4]
@show s.mean.n_i[4] s.std.n_i[4] s.stderr.n_i[4]
@assert size(x.n_in_j) == (4096, 7, 7)
@assert s.mean.n_i[4] ≈ site4.mean
@assert diag(s.mean.n_in_j) ≈ s.mean.n_i

E0 = block_stats(x.m; blocksize=b,
                 transform=m -> projector_energy(model, p0.M, m))
@show E0.estimate E0.stderr exact_energy(lat, model.Ω, model.δ)
```

`x.m` 的尺寸为 `(4096,)`，`x.n_i` 为 `(4096,7)`，`x.n_in_j` 为 `(4096,7,7)`。`x.n_i[1,:]` 是第一轮保留的位串，`x.n_i[:,4]` 才是第 4 个格点的时间序列。这里复用第 1 节的种子，便于核对标量回调和联合回调。两次结果来自同一条随机轨迹。

投影计数能量 $E=S-(M/\langle m\rangle)L\Omega/2$ 含有均值的倒数。将变换交给 `block_stats`，它会在全样本均值和每次删块均值上重新计算能量。这里得到 $-4.35293\pm0.05535$，基态 ED 值为 $-4.36188$。`E0.estimate` 和 `E0.stderr` 是能量及其标准误，`E0.std`、`E0.tau_int`、`E0.ess` 描述输入的原始计数 `m`。

<a id="connected"></a>

## 5. 计算连通关联及其标准误

令 $\rho_i=\langle n_i\rangle$，$Q_{ij}=\langle n_i n_j\rangle$。先对各自的测量值取平均，再相减。

$$
C_{ij}=Q_{ij}-\rho_i\rho_j.
$$

要估计这个差的误差，三条序列必须保持对齐。下面用 `include` 加载[脚本](../examples/observations.jl)里的辅助函数。直接加载只定义函数，不启动另一轮采样。

```julia
include(joinpath(pwd(), "examples", "observations.jl"))

ρ = s.mean.n_i
Q = s.mean.n_in_j
C = Q - ρ * ρ'
i, j = 3, 4
se_C = connected_stderr(x, i, j, b)
@show ρ[i] ρ[j] Q[i,j] ρ[i]*ρ[j] C[i,j]
@show s.stderr.n_in_j[i,j] se_C
@assert issymmetric(C)
@assert diag(C) ≈ ρ .* (1 .- ρ)
```

| 量 | 估计值 | 分块标准误 |
|---|---:|---:|
| $\rho_3$ | 0.60693 | 0.02429 |
| $\rho_4$ | 0.11328 | 0.01934 |
| $Q_{34}$ | 0.01855 | 0.00432 |
| $C_{34}$ | −0.05020 | 0.00840 |

这就解释了开头的差异。$\rho_3\rho_4\approx0.06875$，所以 $C_{34}\approx0.01855-0.06875=-0.05020$。`s.stderr.n_in_j[3,4]` 只给出 $Q_{34}$ 的标准误。`connected_stderr` 每次从三个量中删去相同的一整块，再重算 $C_{34}$，从而保留三者之间的协方差。对角元满足 $C_{ii}=\rho_i(1-\rho_i)$，可用来排查切片或索引错误。

<a id="blocking"></a>

## 6. 用同一批样本选择块长

默认 `output=:samples` 可以直接得到标量序列。下面用相同种子重放第 4 节的轨迹，核对结果后改变块长。如果已经有 `x.n_i`，直接取第 4 列就够了。

```julia
trace = zero_temperature_sse(model, p0, c -> n_i(c, 4);
                             rng=Xoshiro(seed + 1), output=:samples)
@assert trace == x.n_i[:, 4]
@show autocorrelation(trace, 4)

for width in (1, 8, 32, 64, 128, 256)
    r = block_stats(trace; blocksize=width)
    @show width r.nblocks r.stderr r.tau_int connected_stderr(x, 3, 4, width)
end
```

`autocorrelation(trace,4)` 返回延迟 0 到 4 的相关系数，约为 `[1.000, 0.743, 0.597, 0.493, 0.420]`。相邻记录仍高度相关。

| 块长 | 完整块数 | $\rho_4$ 的标准误 | $\tau_{\rm int}$ | $C_{34}$ 的标准误 |
|---:|---:|---:|---:|---:|
| 1 | 4096 | 0.004953 | 0.500 | 0.002696 |
| 8 | 512 | 0.010933 | 2.436 | 0.005301 |
| 32 | 128 | 0.016928 | 5.841 | 0.007487 |
| 64 | 64 | 0.019344 | 7.628 | 0.008395 |
| 128 | 32 | 0.021447 | 9.376 | 0.008805 |
| 256 | 16 | 0.016722 | 5.700 | 0.008212 |

块长 1 时，分块公式对任何非常数序列都会给出 $\tau_{\rm int}=0.5$。这里把样本当成独立数据会把第 4 个格点的标准误低估近四倍。块长增至 256 时只剩 16 个块，误差估计自身也有明显波动。正式计算应增加样本，寻找误差随块长近似稳定且还有足够完整块的范围。

设块长为 $b$，完整块数为 $B$，实际参与统计的记录数 $U=bB$。$s_x$ 是单次观测的样本标准差，分母为 $U-1$，$s_b$ 是各块均值的样本标准差，分母为 $B-1$。对每个分量，包内使用

$$
\mathrm{std}=s_x,\qquad
\mathrm{stderr}=\frac{s_b}{\sqrt B},\qquad
\tau_{\rm int}=\frac{b\,s_b^2}{2s_x^2},\qquad
\mathrm{ESS}=\frac{U}{2\tau_{\rm int}}.
$$

- `tau_int` 的单位是保存的记录间隔。若 `thin=5`，每个间隔对应 5 个 sweep。抽稀后丢失的短延迟信息无法从保存的序列恢复。
- 序列恒定时，`std` 和 `stderr` 为零，`tau_int`、`ess` 为 `NaN`。原始值有变化而所有块均值相同时，`tau_int=0`，`ess=NaN`。
- `blocksize` 默认为 `isqrt(Niter)`，至少要能组成两个完整块。只有统计会舍弃末尾的不完整块。对齐检查时取 `1:s.used`。

<a id="projection"></a>

## 7. 把有限投影偏差与采样误差分开

加长马尔可夫链会提高统计精度。零温时还要检查投影幂是否足够大。七格点问题的希尔伯特空间只有 128 维，可以直接算出有限串长的中点目标，判断偏差来自哪里。

`pair_reference` 是示例脚本中的小系统辅助函数。它用与 SSE 相同的负翻转矩阵元构造 $H$。给定 `M` 时，从等振幅初态出发，重复作用 $S I-H$ 共 $M/2$ 次，每次归一化，再用振幅平方计算对角观测量。省略 `M` 时直接求基态。包内稠密矩阵接口限制为 $L\le12$。

```julia
ref256 = pair_reference(lat, model, 3, 4; M=256)
ref512 = pair_reference(lat, model, 3, 4; M=512)
ref0 = pair_reference(lat, model, 3, 4)
@show ref256 ref512 ref0
@show abs(ref256.C - ref0.C) abs(ref512.C - ref0.C)
```

| 计算方式 | $\langle n_3\rangle$ | $C_{34}$ |
|---|---:|---:|
| 蒙卡，`M=256` | 0.60693 ± 0.02429 | −0.05020 ± 0.00840 |
| 精确投影，`M=256` | 0.60114 | −0.05804 |
| 精确投影，`M=512` | 0.62594 | −0.05034 |
| 基态 ED | 0.62778 | −0.04975 |

`M=256` 时，$C_{34}$ 的有限投影偏差约为 0.00830，与这次蒙卡的一个标准误接近。单看本次随机结果会觉得它非常接近基态。将 `M` 增至 512，精确投影的偏差才降到约 0.00060。对无法做 ED 的尺寸，可固定模型、逐次加倍投影长度，并换独立种子复测。

<a id="memory"></a>

## 8. 大系统怎样节省内存

全矩阵的原始样本仅数组元素就需 $8NL^2$ 字节。例如 $L=100$、$N=50{,}000$ 时约为 4 GB。`:stats` 对每个分量在线更新一组固定大小的累计量，存储随 $L^2$ 增长，与采样次数无关。遍历整个矩阵仍需要每轮 $O(L^2)$ 的工作。

**只需各格点的激发概率和误差**时，传 `n_i` 就可以避免构造整个两点矩阵。如果还需要全链平均密度本身的误差，请把它作为标量一起测量，保留位点之间的相关性。下面的自定义回调返回嵌套命名元组。

```julia
compact = c -> begin
    v = n_i(c)
    (density=count(v) / length(v), sites=(occupations=v, center=v[4]))
end
small = zero_temperature_sse(model, p0, compact;
    rng=Xoshiro(seed + 1), output=:stats, blocksize=b)
@show small.mean.density small.stderr.density small.stderr.sites.center
@assert small.mean.sites.occupations ≈ ρ
```

**只关心一个格点对的连通关联和标准误**时，保留两格点的占据和它们的 `2×2` 乘积矩阵就够了。以下例子把原格点 3、4 映射为局部编号 1、2。每条记录包含 6 个实数，存储开销与系统长度无关。

```julia
pair_only = c -> begin
    v = n_i(c)[[3, 4]]
    (n_i=v, n_in_j=v .* v')
end
two = zero_temperature_sse(model, p0, pair_only;
    rng=Xoshiro(seed + 1), output=:both, blocksize=b)
p = two.stats.mean
C34 = p.n_in_j[1, 2] - p.n_i[1] * p.n_i[2]
@assert C34 ≈ C[3, 4]
@assert connected_stderr(two.samples, 1, 2, b) ≈ se_C
```

**只测一个未连通乘积**时可以直接传 `c -> n_in_j(c,3,4)`。该函数只跟踪选中的两格点。若要在采样结束后更换块长或重做非线性误差传播，请提前保留相关样本。只有 `:stats` 的边际统计量无法重建联合时间序列。

<a id="checks"></a>

## 9. 迁移已有代码并检查结果

旧写法 `(density, boundary_energy)` 仍然返回两列标量。把多个回调放进元组或向量时，每个回调都要返回标量。测量向量或矩阵时，用**一个返回命名元组的回调**，例如 `c -> (rho=n_i(c), energy=boundary_energy(c))`。

下面用很短的链检查返回值嵌套、热化、抽稀和末尾不足一块的处理。这组数据只演示接口。

```julia
check_run = zero_temperature_sse(
    model, (M=256, warmup=12, Niter=10, thin=3), (density, boundary_energy);
    rng=Xoshiro(35), output=:both, blocksize=4, return_info=true)
d = check_run.data
@assert check_run.sweeps == 12 + 10 * 3
@assert size(d.samples) == (10, 2)
@assert (d.stats.nblocks, d.stats.used, d.stats.discarded) == (2, 8, 2)
@assert d.stats.mean[1] ≈ sum(d.samples[1:8, 1]) / 8
```

实践中还可以按下面的顺序排查问题。

- **字段不存在。** 先查看 `keys(r)`。`return_info=true` 多一层 `.data`，`:both` 再区分 `.samples` 和 `.stats`。
- **尺寸变化或出现非有限数。** 对每轮返回同样的字段顺序和形状。统计输入必须有限。需要跨轮保存 `Cell` 时用 `copy(c)`，不要修改借来的组态或共享模型。
- **误差很小但不同链不一致。** 分别检查热化、块长与串长。并行时每条链使用自己的随机数流和可变缓存。见[多线程示例](example_cn.md)。
- **找不到新函数。** 在本地项目根目录用 `julia --project=.` 重启 Julia，运行 `using RydbergQMC; pathof(RydbergQMC)` 确认加载的是当前项目的 `src/RydbergQMC.jl`。

[两种采样入口](functions_cn.md#sample) · [观测量](functions_cn.md#obs) · [统计与自相关](functions_cn.md#stats) · [示例辅助函数](functions_cn.md#examples) · [模拟手册](guide.zh-CN.md)
