# RydbergQMC.jl 函数手册

[English](functions_en.md) · [可运行示例](#quickstart) · [一维链教程](example_cn.md) · [观测专题](observations_cn.md) · [S₂ 专题](entropy_cn.md) · [项目主页](../README.md)

常规计算从 [`SSEModel`](#api-ssemodel) 开始。测量能量用 [有限温度](#api-finite-temperature-sse) 或 [零温投影](#api-zero-temperature-sse)，测量局域激发用 [`occupation_observables`](#api-occupation-observables)，计算熵用 [`renyi2_entropy`](#renyi)。要从头跟着做，可先跑下面的四格点例子。

<a id="index"></a>

## 目录

| 公开接口 | 跳转到函数或类型 |
| --- | --- |
| [格点与相互作用](#lat) | [`rydberg_chain_obc`](#api-rydberg-chain-obc) · [`rydberg_square_obc`](#api-rydberg-square-obc) · [`Lattice`](#api-lattice) · [`add_bond!`](#api-add-bond-mut) · [`check` · Lattice](#api-check-lattice) · [`adjacent_sites`](#api-adjacent-sites) · [`uniform_sample_bond`](#api-uniform-sample-bond) |
| [模型与权重](#model) | [`SSEModel`](#api-ssemodel) · [`construct_Cmat`](#api-construct-cmat) · [`construct_Wbond`](#api-construct-wbond) |
| [运行一条蒙卡链](#sample) | [`finite_temperature_sse`](#api-finite-temperature-sse) · [`zero_temperature_sse`](#api-zero-temperature-sse) |
| [逐步推进采样器](#step) | [`thermal_sampler`](#api-thermal-sampler) · [`projector_sampler`](#api-projector-sampler) · [`sweep!`](#api-sweep-mut) |
| [组态与观测量](#obs) | [`occupation_observables`](#api-occupation-observables) · [`n`](#api-n) · [`n_i`](#api-n-i) · [`n_in_j`](#api-n-in-j) · [`density`](#api-density) · [`state_at`](#api-state-at) · [`state_at!`](#api-state-at-mut) · [`expansion_order`](#api-expansion-order) · [`site_identity_count`](#api-site-identity-count) · [`boundary_energy`](#api-boundary-energy) · [`check` · Cell](#api-check-cell) |
| [从计数估计能量](#energy) | [`finite_energy`](#api-finite-energy) · [`projector_energy`](#api-projector-energy) |
| [统计误差与自相关](#stats) | [`block_stats`](#api-block-stats) · [`autocorrelation`](#api-autocorrelation) |
| [精确对角化](#ed) | [`Hamiltonian`](#api-hamiltonian) · [`exact_energy`](#api-exact-energy) |
| [二阶 Rényi 熵](#renyi) | [`renyi2_entropy` · 从模型采样](#api-renyi2-entropy-model) · [`renyi2_entropy` · 复用端点](#api-renyi2-entropy-saved-endpoints) |
| [公开类型与字段](#types) | [`OperatorKind`](#kinds) · [`Lattice`](#fields-lattice) · [`SSEModel`](#fields-ssemodel) · [`Operator`](#fields-operator) · [`Cell`](#fields-cell) · [`CellSlice`](#fields-cellslice) |
| [索引、复制与显示](#base) | [`Base.length`](#api-base-length) · [`Base.firstindex`](#api-base-firstindex) · [`Base.lastindex`](#api-base-lastindex) · [`Base.getindex`](#api-base-getindex) · [`Base.copy`](#api-base-copy) · [`Base.getproperty` · Cell](#api-base-getproperty-cell) · [`Base.getproperty` · CellSlice](#api-base-getproperty-cellslice) · [`Base.propertynames` · Cell](#api-base-propertynames-cell) · [`Base.propertynames` · CellSlice](#api-base-propertynames-cellslice) · [`Base.show`](#api-base-show) |

**内部实现**<br>
[采样器与内部类型](#storage) · [权重与 Alias 抽样](#weights) · [重建时间切片](#slices) · [对角更新与世界线更新](#update) · [运行、测量与校验](#loop) · [熵计算的调度与结果](#wrapper) · [固定区域 SWAP 与比值法](#swap) · [动态 SWAP 区域](#dynamic) · [投影端点与四链收缩](#endpoint) · [平衡增量与重加权](#equilibrium)

**脚本附录**<br>
[示例脚本](#examples) · [基准与验证脚本](#bench)

手册覆盖 `src/` 中的 175 个具名函数和方法定义、18 个结构体，以及 `examples/` 和 `benchmark/` 中的 26 个脚本函数。重载共享参数说明，每种签名都链接到对应定义。函数名中的 `!` 通常表示原地修改。签名中 `;` 后面是关键字参数，`where F` 等标注是 Julia 的类型参数，调用时由 Julia 推断。

## 记号与计数约定

| 符号 | 在代码中的含义 |
| --- | --- |
| `L`, `N` | 格点总数。格点从 1 编号，`true` 表示激发态，`false` 表示基态。 |
| `Ω`, `δ`, `V` | 拉比频率、失谐、相互作用强度。采用同一能量单位，取 ℏ = 1。`β` 为逆温，`βΩ` 无量纲。 |
| `ϵ`, `S` | `ϵ` 控制双点对角权重的额外平移，默认 0.01。`S = model.shift` 是能量估计中要加回的总常数。 |
| `M` | 热系综用含填充的串容量。零温用完整的偶数串长，中点两侧各有 `M÷2` 个算符。 |
| `K` | `projector_energy` 的 `K` 取整个 `M`。`renyi2_entropy` 的 `K` 是态矢的投影幂，即一条臂或一条自由端点串的长度。要匹配零温中点的投影幂，选 `M = 2K`。 |
| `p` | `state_at(c,p)` 给出作用 `p` 个算符后的占据，允许 `0:M`。`c[p]` 是第 `p` 个算符的切片，允许 `1:M`。 |

<a id="quickstart"></a>

## 从四格点链开始

在项目根目录运行 `julia --project=. -t 4`，先执行下面的建模代码，再任选一段。示例用短链检查调用方式。正式计算还需增大串长、热化轮数和样本量，比较不同块长的误差。

```julia
using RydbergQMC, Random
lat = rydberg_chain_obc(4, 1.2^6)
model = SSEModel(lat; Ω=1.0, δ=1.5, ϵ=0.01)
@assert check(lat) == "all proper"
```

### 有限温度能量

第 1 列是展开阶数，第 2 列是平均激发密度。`block_stats` 先求均值，再将能量公式应用于均值和每次删块均值。`exact_energy` 给出同一逆温下的总能量参考值。

```julia
β = 1.0
plan = (M=128, warmup=500, Niter=4000, thin=1)
t = finite_temperature_sse(model, β, plan, (expansion_order, density);
                           rng=Xoshiro(17), return_info=true, cutoff=:error)
@assert size(t.data) == (plan.Niter, 2)
Eβ = block_stats(t.data[:, 1]; blocksize=100,
                 transform=n -> finite_energy(model, β, n))
@show Eβ.estimate Eβ.stderr t.peak_count
@show exact_energy(lat, model.Ω, model.δ; β)
```

### 零温能量的两个估计量

第一列记录 `Site` 的个数。计数估计量含有均值的倒数，逐样本取倒数会改变结果。第二列记录边界局域能量。两者在有限投影长度时可以不同，延长投影后应趋向同一基态能量。

```julia
p0 = (M=192, warmup=500, Niter=4000, thin=1)
z = zero_temperature_sse(model, p0, (site_identity_count, boundary_energy);
                         rng=Xoshiro(18))
E0 = block_stats(z[:, 1]; blocksize=100,
                 transform=m -> projector_energy(model, p0.M, m))
edge = block_stats(z[:, 2]; blocksize=100)
@show E0.estimate E0.stderr edge.estimate edge.stderr
@show exact_energy(lat, model.Ω, model.δ)
```

### 局域激发数与连通关联函数

`occupation_observables` 每轮只读取一次中点。`:stats` 逐项累积均值与方差，不保留全部矩阵。`stderr.n_in_j` 对应原始乘积，连通量的标准误要对各个矩同步删块，详见[完整脚本](../examples/observations.jl)。

```julia
r0 = zero_temperature_sse(model, (M=192, warmup=500, Niter=4000),
                          occupation_observables; rng=Xoshiro(19),
                          output=:stats, blocksize=100)
rho = r0.mean.n_i
C = r0.mean.n_in_j .- rho * rho'
@show rho C[1, 3] r0.std.n_i[1] r0.stderr.n_i[1] r0.tau_int.n_i[1]
@assert C[1, 1] ≈ rho[1] * (1 - rho[1])
```

### 用模型计算 S₂

`profile=true` 在同一结果中保留空集、`[1]` 和 `[1,2]`。`trips` 记录各条独立链在最短和最长区域间完成的往返次数。

```julia
r = renyi2_entropy(model; K=96, A=[1, 2], method=:dynamic,
                   runs=6, warmup=500, keep=4000, seed=20, profile=true)
@assert r.curve[1].status == :exact && r.curve[3].l == 2
@show r.S2 r.stderr r.status r.diagnostics.trips
```

### 用已知振幅检查端点接口

这里人为构造六份相同的端点频数，表示等振幅的 `00` 和 `11`。单格点纯度为 1/2，因此 `S₂ = ln 2`。这个例子只检验数据格式与收缩结果。真实误差条需用独立采样的链估计。

```julia
chains = [[Bool[0, 0], Bool[1, 1]] for _ in 1:6]
bell = renyi2_entropy(chains, 2; A=[1], seed=21)
@assert bell.S2 ≈ log(2)
```

<a id="lat"></a>

## 01 · 格点与相互作用

[↑ 目录](#index) · [English](functions_en.md#lat)

[`rydberg_chain_obc`](#api-rydberg-chain-obc) · [`rydberg_square_obc`](#api-rydberg-square-obc) · [`Lattice`](#api-lattice) · [`add_bond!`](#api-add-bond-mut) · [`check` · Lattice](#api-check-lattice) · [`adjacent_sites`](#api-adjacent-sites) · [`uniform_sample_bond`](#api-uniform-sample-bond)

规整开边界阵列可以直接用前两个函数。自定义几何时先用 `Lattice(L)`，再对每个需要的格点对调用一次 `add_bond!`，最后用 `check(lat)` 验证矩阵与边表一致。

<a id="api-rydberg-chain-obc"></a>

### `rydberg_chain_obc`

创建晶格间距为一个长度单位的一维开链，对所有原子对保留范德瓦耳斯作用。

```text
rydberg_chain_obc(L::Integer, V::Real)
```

| 参数 | 含义 |
| --- | --- |
| `L` | 正整数，链上的原子数。 |
| `V` | 最近邻相互作用能，须能转为有限 `Float64`。若以阻塞半径表示，填 `Ω*(Rb/a)^6`，其中 `a` 是晶格间距。 |

**返回值与副作用**<br>
返回 `Lattice`。对 `i<j`，耦合能为 `V/(j-i)^6`。两端之间使用实际格距。

[`src/Lattice.jl · L72`](../src/Lattice.jl#L72) · [English](functions_en.md#api-rydberg-chain-obc) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-rydberg-square-obc"></a>

### `rydberg_square_obc`

创建二维开边界矩形阵列，横纵晶格间距相同。

```text
rydberg_square_obc(Lx::Integer, Ly::Integer, V::Real)
```

| 参数 | 含义 |
| --- | --- |
| `Lx` | 沿 x 方向的格点数，正整数。 |
| `Ly` | 沿 y 方向的格点数，正整数。编号 `i=x+(y-1)*Lx` 中 x 先变化。 |
| `V` | 最近邻耦合能，须能转为有限 `Float64`。每对原子的耦合为 `V/(Δx²+Δy²)^3`。 |

**返回值与副作用**<br>
返回有 `Lx*Ly` 个格点的 `Lattice`，包含对角方向和更远的格点对。

[`src/Lattice.jl · L87`](../src/Lattice.jl#L87) · [English](functions_en.md#api-rydberg-square-obc) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-lattice"></a>

### `Lattice`

创建一个空的无向相互作用图，之后可用 `add_bond!` 添加原子对。

```text
Lattice(L::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `L` | 格点总数，正整数。编号为 `1:L`。 |

**返回值与副作用**<br>
返回 `Lattice`。两个矩阵初值均为零，边表为空。构造 `SSEModel` 至少需要两个格点。

[`src/Lattice.jl · L16`](../src/Lattice.jl#L16) · [English](functions_en.md#api-lattice) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-add-bond-mut"></a>

### `add_bond!`

向自定义图中登记一条无向边，并设置该原子对的相互作用。

```text
add_bond!(lat::Lattice, node1::Integer, node2::Integer, V::Real)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 待修改的 `Lattice`。建议先建完图再创建模型。 |
| `node1` | 第一个格点的编号，在 `1:lat.L` 内。 |
| `node2` | 另一格点的编号。两个编号必须不同，每对只能登记一次，交换顺序也算重复。 |
| `V` | 有限实数耦合能。填 0 仍会登记一条边。 |

**返回值与副作用**<br>
同步修改邻接矩阵、相互作用矩阵、边表及计数，返回同一个 `lat`。

[`src/Lattice.jl · L29`](../src/Lattice.jl#L29) · [English](functions_en.md#api-add-bond-mut) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-check-lattice"></a>

### `check` · Lattice

核对两种矩阵和边表所描述的图是否一致。

```text
check(lat::Lattice)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 要检查的格点图。检查尺寸、边数、重复边、对称性、对角元和有限性。 |

**返回值与副作用**<br>
通过时返回 `"all proper"`，失败时抛出异常。组态检查用同名的 `check(c)`。

[`src/Lattice.jl · L43`](../src/Lattice.jl#L43) · [English](functions_en.md#api-check-lattice) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-adjacent-sites"></a>

### `adjacent_sites`

列出与指定格点相连的所有格点。

```text
adjacent_sites(lat::Lattice, site::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 格点图。邻接关系由登记记录决定，零强度边也在内。 |
| `site` | 中心格点编号，在 `1:lat.L` 内。 |

**返回值与副作用**<br>
返回按编号递增排列的整数向量。孤立格点得到空向量。

[`src/Lattice.jl · L63`](../src/Lattice.jl#L63) · [English](functions_en.md#api-adjacent-sites) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="api-uniform-sample-bond"></a>

### `uniform_sample_bond`

在已登记的边上等概率抽取一条边，每条边的概率为 `1/lat.Nbond`。

```text
uniform_sample_bond(rng::AbstractRNG, lat::Lattice)
uniform_sample_bond(lat::Lattice)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 可选的首个位置参数。省略时使用 `Random.default_rng()`。 |
| `lat` | 至少含一条已登记边的图。抽样概率与耦合强度无关。 |

**返回值与副作用**<br>
返回 `(i,j)`，其中 `i<j`。只推进随机数流。

[`src/Lattice.jl · L65`](../src/Lattice.jl#L65) · [`src/Lattice.jl · L69`](../src/Lattice.jl#L69) · [English](functions_en.md#api-uniform-sample-bond) · [↑ 本节](#lat) · [↑ 目录](#index)

<a id="model"></a>

## 02 · 模型与权重

[↑ 目录](#index) · [English](functions_en.md#model)

用 `SSEModel` 一次性计算所有权重。失谐均分给所有格点对，包括相互作用为零的格点对。对 `i<j`，令 `d = δ/(L−1)`、`u = min(d, 2d−Vᵢⱼ)`，则 `Cᵢⱼ = max(0,−u) + ϵ·abs(u)`。`ϵ` 改变采样权重和总平移量，物理哈密顿量保持不变。

<a id="api-ssemodel"></a>

### `SSEModel`

一次性预计算 SSE 采样需要的平移、对角权重和别名表。同一模型可供多条独立链共享。

```text
SSEModel(lat::Lattice; Ω::Real, δ::Real, ϵ::Real=0.01)
SSEModel(lat::Lattice, p::NamedTuple)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 已建好的 `Lattice`，至少两个格点。构造时检查并复制相互作用矩阵。 |
| `Ω` | 非负有限的 Rabi 频率，单格点算符权重为 `Ω/2`。投影采样要求 `Ω>0`。 |
| `δ` | 有限实数，统一失谐。哈密顿量中的项为 `−δ∑ᵢnᵢ`。 |
| `ϵ` | 无量纲、非负、有限，默认 `0.01`。调节对角权重和常数平移，影响采样与有限幂收敛。 |
| `p` | 另一种调用形式使用命名元组，必填 `Ω`、`δ`，可选 `ϵ`。此构造器忽略其余字段。 |

**返回值与副作用**<br>
得到 `SSEModel`。模型内的数组按只读使用。修改原图后需重新构造模型。换算能量时使用同一个模型的 `shift`。

[`src/Model.jl · L92`](../src/Model.jl#L92) · [`src/Model.jl · L129`](../src/Model.jl#L129) · [English](functions_en.md#api-ssemodel) · [↑ 本节](#model) · [↑ 目录](#index)

<a id="api-construct-cmat"></a>

### `construct_Cmat`

为所有格点对计算 SSE 常数平移矩阵，供检查分解与旧接口使用。

```text
construct_Cmat(lat::Lattice, δ::Real, ϵ::Real)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 包含相互作用矩阵的格点图，至少两个格点。 |
| `δ` | 每格点的失谐，内部会除以 `L-1`。 |
| `ϵ` | 非负正则化系数，此处必须显式传入。 |

**返回值与副作用**<br>
返回 `L × L` 矩阵。只有严格上三角 `i<j` 存储 `Cᵢⱼ`，其余元素为零。

[`src/Model.jl · L58`](../src/Model.jl#L58) · [English](functions_en.md#api-construct-cmat) · [↑ 本节](#model) · [↑ 目录](#index)

<a id="api-construct-wbond"></a>

### `construct_Wbond`

构造每种双格点占据对应的权重矩阵。

```text
construct_Wbond(lat::Lattice, δ::Real, C::AbstractMatrix)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 与构造 `C` 时相同的格点图。 |
| `δ` | 构造 `C` 时使用的单格点失谐。 |
| `C` | `construct_Cmat` 返回的 `L × L` 平移矩阵。 |

**返回值与副作用**<br>
按 `00,01,10,11` 返回四个矩阵组成的向量。只读取 `i<j`。对应元素为 `C`、`C+d`、`C+d`、`C+2d−V`，其中 `d=δ/(L−1)`。

[`src/Model.jl · L68`](../src/Model.jl#L68) · [English](functions_en.md#api-construct-wbond) · [↑ 本节](#model) · [↑ 目录](#index)

<a id="sample"></a>

## 03 · 运行一条蒙卡链

[↑ 目录](#index) · [English](functions_en.md#sample)

`output` 和 `blocksize` 是采样函数的关键字，写在分号后面。`observe` 返回的结构决定每个统计量的形状。独立链各用自己的随机数流和可变缓存。

| `observe` | 原始样本 | `stats.mean` |
| --- | --- | --- |
| `n` | `Niter` | `Float64` |
| `n_i` | `Niter × L` | `L` |
| `n_in_j` | `Niter × L × L` | `L × L` |
| `occupation_observables` | 以上三个字段 | `.n`、`.n_i`、`.n_in_j` |
| `(density, c -> n_i(c,1))` | `Niter × 2` | `2` |

`std` 是原始样本标准差，分母为 `used−1`。`stderr` 是块均值的样本标准差除以 `√nblocks`。`tau_int` 是按保留样本间隔计的积分自相关时间，`ess` 是有效样本数。常数序列后两项为 `NaN`。改变块长并检查误差是否稳定。

<a id="api-finite-temperature-sse"></a>

### `finite_temperature_sse`

创建热系综采样器并运行一条马尔可夫链。测量展开阶数时可将 `expansion_order` 作为回调。

```text
finite_temperature_sse(
    lat::Lattice, p::NamedTuple, params::NamedTuple, observe::F;
    kwargs...) where F
finite_temperature_sse(
    model::SSEModel, β::Real, params::NamedTuple, observe::F;
    rng::AbstractRNG=Random.default_rng(), initial=nothing, kwargs...) where F
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 使用显式物理参数时的格点图。 |
| `p` | 物理参数命名元组。需 `β, Ω, δ`，可选 `ϵ=0.01`。 |
| `p.β` | 必填，有限正逆温。 |
| `p.Ω` | 必填，有限的拉比频率。允许为零，不能为负。 |
| `p.δ` | 必填，所有格点的统一失谐，取有限实数。 |
| `p.ϵ` | 可选，非负有限的对角权重正则化系数，默认 `0.01`。 |
| `model` | 已预计算的 `SSEModel`。采用此形式可重复利用同一组权重。 |
| `β` | 显式传模型时的逆温。必须有限且严格大于 0。 |
| `params` | 包含以下字段的采样计划命名元组。 |
| `params.M` | 必填正整数，固定算符串容量，包含填充位置。若阶数接近上限应增大 `M`。 |
| `params.Niter` | 必填正整数，热化和抽稀之后保留的测量行数。 |
| `params.warmup` | 非负整数，开始测量前丢弃的 sweep 数，默认 0。 |
| `params.thin` | 每保留一行前推进的 sweep 数，正整数，默认 1。总轮数为 `warmup + thin*Niter`。 |
| `observe` | 每次保留样本时调用一次 `f(c)`，可返回实标量、向量、矩阵或由这些组成的嵌套命名元组。形状、字段名及顺序必须固定。若直接传回调元组或向量，各回调都须返回标量。 |
| `rng` | 随机数生成器，默认 `Random.default_rng()`。独立链可各用不同种子的 `Xoshiro`。 |
| `initial` | 初始占据序列，长度为格点数，可转换为布尔向量。默认 `nothing`，随机初始化。 |
| `kwargs` | 透传的关键字。格点形式也接受 `rng`、`initial`。两种形式都接受以下六个选项。 |
| `output` | `:samples`（默认）保存完整样本，`:stats` 只保留在线统计，`:both` 返回同一条链的 `(; samples, stats)`。 |
| `blocksize` | 统计模式下每个完整块的记录数，`nothing` 表示取 `isqrt(params.Niter)`。须为正整数，至少能分两块。`:samples` 忽略此选项。 |
| `copy_cell` | 默认 `false`，回调借用当前组态。设为 `true` 时每条测量先复制可变状态，各观测共享这一份副本。 |
| `check_every` | 一致性检查的间隔，单位为 sweep，含热化期。非负整数，默认 0 关闭。 |
| `cutoff` | 有限温度下，热化后峰值阶数达到 `0.95M` 时用 `:warn` 提示、`:error` 报错或 `:ignore` 忽略。默认 `:warn`。投影采样不会触发此检查。 |
| `return_info` | 默认 `false`。设为 `true` 时将数据和采样诊断一起返回。 |

**返回值与副作用**<br>
`:samples` 返回以 `Niter` 为第一维的 `Float64` 数组，命名元组逐字段保存。回调集合每个函数占一列。`:stats` 逐分量返回 `mean`、`std`、`stderr`、`tau_int`、`ess` 及整条链的 `nblocks`、`blocksize`、`used`、`discarded`。不完整尾块仅从统计中剔除。`return_info=true` 时所选结果放在 `data`，另有 `warmup`、`thin`、`sweeps`、`peak_count` 和 `near_cutoff`。峰值涵盖热化后的所有轮次。

[`src/Sampling.jl · L88`](../src/Sampling.jl#L88) · [`src/Sampling.jl · L92`](../src/Sampling.jl#L92) · [English](functions_en.md#api-finite-temperature-sse) · [↑ 本节](#sample) · [↑ 目录](#index)

<a id="api-zero-temperature-sse"></a>

### `zero_temperature_sse`

创建两端自由的投影采样器并运行一条链。用 `occupation_observables` 在投影中点同时测量密度、局域占据和两点乘积。

```text
zero_temperature_sse(
    lat::Lattice, p::NamedTuple, params::NamedTuple, observe::F;
    kwargs...) where F
zero_temperature_sse(
    model::SSEModel, params::NamedTuple, observe::F;
    rng::AbstractRNG=Random.default_rng(), initial=nothing, kwargs...) where F
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 使用显式物理参数时的格点图。 |
| `p` | 物理参数命名元组。需 `Ω, δ`，可选 `ϵ=0.01`。多余的 `β` 字段会忽略。 |
| `p.Ω` | 必填，有限的拉比频率。要求严格大于零。 |
| `p.δ` | 必填，所有格点的统一失谐，取有限实数。 |
| `p.ϵ` | 可选，非负有限的对角权重正则化系数，默认 `0.01`。 |
| `model` | 已预计算的 `SSEModel`。采用此形式可重复利用同一组权重。要求 `Ω>0`。 |
| `params` | 包含以下字段的采样计划命名元组。 |
| `params.M` | 必填正偶数，整条投影串的长度。中点左右各有 `M÷2` 个算符。 |
| `params.Niter` | 必填正整数，热化和抽稀之后保留的测量行数。 |
| `params.warmup` | 非负整数，开始测量前丢弃的 sweep 数，默认 0。 |
| `params.thin` | 每保留一行前推进的 sweep 数，正整数，默认 1。总轮数为 `warmup + thin*Niter`。 |
| `observe` | 每次保留样本时调用一次 `f(c)`，可返回实标量、向量、矩阵或由这些组成的嵌套命名元组。形状、字段名及顺序必须固定。若直接传回调元组或向量，各回调都须返回标量。 |
| `rng` | 随机数生成器，默认 `Random.default_rng()`。独立链可各用不同种子的 `Xoshiro`。 |
| `initial` | 初始占据序列，长度为格点数，可转换为布尔向量。默认 `nothing`，随机初始化。 |
| `kwargs` | 透传的关键字。格点形式也接受 `rng`、`initial`。两种形式都接受以下六个选项。 |
| `output` | `:samples`（默认）保存完整样本，`:stats` 只保留在线统计，`:both` 返回同一条链的 `(; samples, stats)`。 |
| `blocksize` | 统计模式下每个完整块的记录数，`nothing` 表示取 `isqrt(params.Niter)`。须为正整数，至少能分两块。`:samples` 忽略此选项。 |
| `copy_cell` | 默认 `false`，回调借用当前组态。设为 `true` 时每条测量先复制可变状态，各观测共享这一份副本。 |
| `check_every` | 一致性检查的间隔，单位为 sweep，含热化期。非负整数，默认 0 关闭。 |
| `cutoff` | 有限温度下，热化后峰值阶数达到 `0.95M` 时用 `:warn` 提示、`:error` 报错或 `:ignore` 忽略。默认 `:warn`。投影采样不会触发此检查。 |
| `return_info` | 默认 `false`。设为 `true` 时将数据和采样诊断一起返回。 |

**返回值与副作用**<br>
`:samples` 返回以 `Niter` 为第一维的 `Float64` 数组，命名元组逐字段保存。回调集合每个函数占一列。`:stats` 逐分量返回 `mean`、`std`、`stderr`、`tau_int`、`ess` 及整条链的 `nblocks`、`blocksize`、`used`、`discarded`。不完整尾块仅从统计中剔除。`return_info=true` 时所选结果放在 `data`，另有 `warmup`、`thin`、`sweeps`、`peak_count` 和 `near_cutoff`。峰值涵盖热化后的所有轮次。

[`src/Sampling.jl · L110`](../src/Sampling.jl#L110) · [`src/Sampling.jl · L114`](../src/Sampling.jl#L114) · [English](functions_en.md#api-zero-temperature-sse) · [↑ 本节](#sample) · [↑ 目录](#index)

<a id="step"></a>

## 04 · 逐步推进采样器

[↑ 目录](#index) · [English](functions_en.md#step)

先建立一个采样器，再反复调用 `sweep!`。需要保存某一轮的完整组态时使用 `copy(c)`，只保存占据则可用 `state_at(c,p)`。

<a id="api-thermal-sampler"></a>

### `thermal_sampler`

建立有限温度 SSE 采样器，便于手动热化、扫描和测量。

```text
thermal_sampler(
    model::SSEModel, β::Real, M::Integer;
    rng::AbstractRNG=Random.default_rng(), initial=nothing)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 预先建立的 `SSEModel`。 |
| `β` | 有限正逆温度，与模型总提议权重的乘积须有限。 |
| `M` | 正整数展开截断，也是包含占位符的固定串长。若展开阶数经常接近上限，应增大它。 |
| `rng` | 默认 `Random.default_rng()`。并行独立链可分别传入不同种子的生成器。 |
| `initial` | 长度为 `model.L` 的初始二进制占据，内部会复制。默认为 `nothing`，即随机初始化。 |

**返回值与副作用**<br>
返回未热化的 `Sampler{Thermal}`。每次调用 `sweep!(s)` 前进一步。

[`src/Updates.jl · L22`](../src/Updates.jl#L22) · [English](functions_en.md#api-thermal-sampler) · [↑ 本节](#step) · [↑ 目录](#index)

<a id="api-projector-sampler"></a>

### `projector_sampler`

建立虚时间两端自由的零温投影 SSE 采样器。

```text
projector_sampler(
    model::SSEModel, M::Integer;
    rng::AbstractRNG=Random.default_rng(), initial=nothing)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已预计算且 `Ω > 0` 的 `SSEModel`。 |
| `M` | 单条投影串的完整长度，必须是正偶数。中点位于第 `M÷2` 个算符之后。 |
| `rng` | 默认 `Random.default_rng()`。独立链应使用独立随机数流。 |
| `initial` | 初始化时复制的 `model.L` 个二进制占据。默认 `nothing` 表示随机起态，后续扫描可改变起态。 |

**返回值与副作用**<br>
返回未热化的 `Sampler{Projector}`。用 `sweep!(s)` 迭代，增大 `M` 检查投影收敛性。

[`src/Updates.jl · L30`](../src/Updates.jl#L30) · [English](functions_en.md#api-projector-sampler) · [↑ 本节](#step) · [↑ 目录](#index)

<a id="api-sweep-mut"></a>

### `sweep!`

推进一整轮蒙特卡洛更新，先扫描全部对角位置，再逐格点更新世界线线段。

```text
sweep!(s::Sampler)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 由 `thermal_sampler` 或 `projector_sampler` 创建的采样器。每条独立链使用各自的采样器。 |

**返回值与副作用**<br>
更新采样器并返回其当前 `s.cell`。下一轮会复用同一对象，若要持久保存可用 `copy(sweep!(s))`。

[`src/Updates.jl · L204`](../src/Updates.jl#L204) · [English](functions_en.md#api-sweep-mut) · [↑ 本节](#step) · [↑ 目录](#index)

<a id="obs"></a>

## 05 · 组态与观测量

[↑ 目录](#index) · [English](functions_en.md#obs)

[`occupation_observables`](#api-occupation-observables) · [`n`](#api-n) · [`n_i`](#api-n-i) · [`n_in_j`](#api-n-in-j) · [`density`](#api-density) · [`state_at`](#api-state-at) · [`state_at!`](#api-state-at-mut) · [`expansion_order`](#api-expansion-order) · [`site_identity_count`](#api-site-identity-count) · [`boundary_energy`](#api-boundary-energy) · [`check` · Cell](#api-check-cell)

`density(c)` 返回空间平均值。单格点用 `n_i(c,i)`。指定其他时间片用 `state_at(c,p)[i]`。投影中点取 `p=c.M÷2`，有限温度的初态取 `p=0`。

<a id="api-occupation-observables"></a>

### `occupation_observables`

只读取一次热边界或投影中点的状态，同时测量密度、局域占据和两点占据乘积。

```text
occupation_observables(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 当前热组态或投影组态。直接调用时会创建独立的占据快照，直接作为采样回调时内部复用缓冲区。 |

**返回值与副作用**<br>
返回含 `n`、`n_i`、`n_in_j` 的命名元组。向量和惰性矩阵共享同一快照，均按只读处理。连通关联为 `⟨nᵢnⱼ⟩ − ⟨nᵢ⟩⟨nⱼ⟩`，其误差需对三项同步删块，示例见 `examples/observations.jl`。

[`src/Observations.jl · L42`](../src/Observations.jl#L42) · [English](functions_en.md#api-occupation-observables) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-n"></a>

### `n`

计算单个组态的空间平均激发密度，与 `density(c)` 等价。

```text
n(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 有限温度时读取 `c.initial`，零温投影时读取串中点 `c.M÷2` 的占据。 |

**返回值与副作用**<br>
返回激发格点数除以 `c.L`，范围为 0 到 1。字段 `c.n` 另用于记录算符数。

[`src/Observations.jl · L2`](../src/Observations.jl#L2) · [English](functions_en.md#api-n) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-n-i"></a>

### `n_i`

读取一次测量中所有格点或单个格点的激发占据。

```text
n_i(c::Cell)
n_i(c::Cell, i::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 有限温度组态读取初态，投影组态读取串中点。 |
| `i` | 单格点形式中的格点编号，范围为 `1:c.L`。 |

**返回值与副作用**<br>
直接调用 `n_i(c)` 返回独立的长度为 `c.L` 的 `Vector{Bool}` 快照。`n_i(c,i)` 返回相应的 `Bool`。将 `n_i` 直接用作采样回调时，内部会复用临时向量。

[`src/Observations.jl · L8`](../src/Observations.jl#L8) · [`src/Observations.jl · L9`](../src/Observations.jl#L9) · [English](functions_en.md#api-n-i) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-n-in-j"></a>

### `n_in_j`

测量等时占据乘积 `nᵢnⱼ`，可选择整张矩阵或一个格点对。

```text
n_in_j(c::Cell)
n_in_j(c::Cell, i::Integer, j::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 测量热边界或投影中点占据的组态。 |
| `i` | 单对形式中的第一个格点编号，范围为 `1:c.L`。 |
| `j` | 单对形式中的第二个格点编号，范围为 `1:c.L`。允许 `j == i`。 |

**返回值与副作用**<br>
直接调用 `n_in_j(c)` 返回基于独立快照的只读惰性布尔矩阵，形状为 `c.L × c.L`。`n_in_j(c,i,j)` 只跟踪两个格点的翻转，返回一个 `Bool`。样本均值估计未连通关联 `⟨nᵢnⱼ⟩`。

[`src/Observations.jl · L19`](../src/Observations.jl#L19) · [`src/Observations.jl · L20`](../src/Observations.jl#L20) · [English](functions_en.md#api-n-in-j) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-density"></a>

### `density`

计算一次组态中处于激发态的格点比例。

```text
density(c::Cell{Thermal})
density(c::Cell{Projector})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 有限温度组态读取 `c.initial`，零温投影组态读取 `state_at(c, c.M÷2)`。 |

**返回值与副作用**<br>
返回激发数除以 `c.L` 得到的标量，范围为 0 到 1。

[`src/Cell.jl · L67`](../src/Cell.jl#L67) · [`src/Cell.jl · L68`](../src/Cell.jl#L68) · [English](functions_en.md#api-density) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-state-at"></a>

### `state_at`

重建指定位置的完整占据，适合需要独立保存结果的观测。

```text
state_at(c::Cell, p::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 待测量的热组态或投影组态。 |
| `p` | 已作用的算符个数，范围为 `0:c.M`。取 `0` 或 `c.M` 可读取两端。 |

**返回值与副作用**<br>
返回新分配的长度为 `c.L` 的布尔向量。频繁测量可用 `state_at!`。

[`src/Cell.jl · L64`](../src/Cell.jl#L64) · [English](functions_en.md#api-state-at) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-state-at-mut"></a>

### `state_at!`

从初态回放前 `p` 个算符中的翻转，复用工作缓冲区重建占据。

```text
state_at!(dst::AbstractVector{Bool}, c::Cell, p::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `dst` | 可写、从 1 开始且长度为 `c.L` 的布尔向量，不能与 `c.initial` 共享存储。 |
| `c` | 提供初态及算符串的组态。 |
| `p` | 已作用的算符个数，范围为 `0:c.M`。0 表示初态，投影串中点取 `c.M÷2`。 |

**返回值与副作用**<br>
覆盖并返回 `dst`，保留原组态。若需跨调用保存状态，先复制缓冲区。

[`src/Cell.jl · L49`](../src/Cell.jl#L49) · [English](functions_en.md#api-state-at-mut) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-expansion-order"></a>

### `expansion_order`

测量有限温度随机级数展开的当前阶数。

```text
expansion_order(c::Cell{Thermal})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 有限温度组态 `Cell{Thermal}`。 |

**返回值与副作用**<br>
返回非占位算符数 `c.n`。先对样本求均值，再将其传给 `finite_energy`。

[`src/Cell.jl · L31`](../src/Cell.jl#L31) · [English](functions_en.md#api-expansion-order) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-site-identity-count"></a>

### `site_identity_count`

统计投影串中的单点恒等算符，供零温能量估计使用。

```text
site_identity_count(c::Cell{Projector})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 零温投影组态 `Cell{Projector}`。 |

**返回值与副作用**<br>
返回 `Site` 的数量 `c.n`。将样本均值和完整串长传给 `projector_energy`。

[`src/Cell.jl · L32`](../src/Cell.jl#L32) · [English](functions_en.md#api-site-identity-count) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-boundary-energy"></a>

### `boundary_energy`

用等振幅试探态和自由投影端点测量单个组态的局域能量。

```text
boundary_energy(c::Cell{Projector})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 使用 `c.initial` 的零温投影组态，哈密顿量参数来自 `c.model`。 |

**返回值与副作用**<br>
返回全系统能量样本 `−LΩ/2 − δ∑ᵢnᵢ + ∑ᵢ<ⱼ Vᵢⱼ nᵢnⱼ`，可直接对样本求均值。

[`src/Cell.jl · L74`](../src/Cell.jl#L74) · [English](functions_en.md#api-boundary-energy) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="api-check-cell"></a>

### `check` · Cell

逐个回放算符，核对组态维数、格点、正权重和计数是否一致。

```text
check(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 待验证的组态。有限温度时要求世界线闭合，投影时要求串长为偶数且不含占位符。 |

**返回值与副作用**<br>
通过时返回 `"all proper"`，失败时抛出异常。保留原组态。

[`src/Cell.jl · L134`](../src/Cell.jl#L134) · [English](functions_en.md#api-check-cell) · [↑ 本节](#obs) · [↑ 目录](#index)

<a id="energy"></a>

## 06 · 从计数估计能量

[↑ 目录](#index) · [English](functions_en.md#energy)

所有能量均为系统总能量。每格点能量和相应标准误都要除以 `model.L`。计数轨迹可直接交给 [`block_stats`](#api-block-stats) 的 `transform` 处理。

<a id="api-finite-energy"></a>

### `finite_energy`

由有限温度 SSE 展开阶数的平均值估计总内能。

```text
finite_energy(model::SSEModel, β::Real, mean_n::Real)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 生成样本的 `SSEModel`。 |
| `β` | 生成样本时使用的有限正逆温。 |
| `mean_n` | `expansion_order` 的有限非负平均值，不计填充算符。 |

**返回值与副作用**<br>
返回 `model.shift - mean_n/β`。可作为 `block_stats` 的均值变换。

[`src/Model.jl · L138`](../src/Model.jl#L138) · [English](functions_en.md#api-finite-energy) · [↑ 本节](#energy) · [↑ 目录](#index)

<a id="api-projector-energy"></a>

### `projector_energy`

用零温投影串中单格点恒等算符数的均值估计总能量。

```text
projector_energy(model::SSEModel, K::Integer, mean_m::Real)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 生成样本的模型，要求 `Ω>0`。 |
| `K` | 整条算符串长度，等于 `params.M`。本函数要求 `K>0`，投影采样器还要求偶数。 |
| `mean_m` | `site_identity_count` 的平均值，须在 `(0,K]` 内。先取均值再求倒数。 |

**返回值与副作用**<br>
返回 `model.shift - (K/mean_m)*(model.L*model.Ω/2)`。配合 `block_stats` 时对每个删块均值都做此变换。

[`src/Model.jl · L144`](../src/Model.jl#L144) · [English](functions_en.md#api-projector-energy) · [↑ 本节](#energy) · [↑ 目录](#index)

<a id="stats"></a>

## 07 · 统计误差与自相关

[↑ 目录](#index) · [English](functions_en.md#stats)

`blocksize` 和 `maxlag` 都按保存的样本计。`thin=5` 时，长度 20 的块跨越 100 个 sweep。

<a id="api-block-stats"></a>

### `block_stats`

把连续样本分成等长的不重叠块，对均值的函数做删块 jackknife，估计统计误差。

```text
block_stats(
    samples::AbstractVector{<:Real};
    blocksize::Integer=isqrt(length(samples)), transform=identity)
```

| 参数 | 含义 |
| --- | --- |
| `samples` | 按采样先后排列、已丢弃热化期的有限实数向量。 |
| `blocksize` | 每块的记录数，默认 `isqrt(length(samples))`。必须能组成至少两个完整块。尾部不完整块从全部统计中剔除。 |
| `transform` | 默认 `identity`。将函数作用在整体均值及每次删块均值上，要求每次都返回有限实数。适合非线性的投影能量估计。 |

**返回值与副作用**<br>
返回 `estimate`、`stderr`、`nblocks`、`blocksize`、`used` 和 `discarded`。`std` 为变换前完整块样本的标准差，分母为 `used−1`。另有用原始序列估计的积分自相关时间 `tau_int` 与有效样本数 `ess=used/(2tau_int)`。常数序列这两项为 `NaN`。改变块长检查误差是否稳定。

[`src/Analysis.jl · L31`](../src/Analysis.jl#L31) · [English](functions_en.md#api-block-stats) · [↑ 本节](#stats) · [↑ 目录](#index)

<a id="api-autocorrelation"></a>

### `autocorrelation`

计算从零延迟开始的归一化自相关。各延迟只累加重叠部分的中心化乘积，统一除以全序列的离差平方和。

```text
autocorrelation(samples::AbstractVector{<:Real}, maxlag::Integer)
```

| 参数 | 含义 |
| --- | --- |
| `samples` | 按时间排列的实数向量。转换到 `Float64` 后需全部有限。 |
| `maxlag` | 最大延迟，`0 ≤ maxlag < length(samples)`。单位是保存的记录间隔，一次间隔相当于 `thin` 个 sweep。 |

**返回值与副作用**<br>
返回长度 `maxlag+1` 的向量，索引 `k+1` 对应延迟 `k`。非常数序列首项为 1，常数序列全部为 `NaN`。

[`src/Analysis.jl · L84`](../src/Analysis.jl#L84) · [English](functions_en.md#api-autocorrelation) · [↑ 本节](#stats) · [↑ 目录](#index)

<a id="ed"></a>

## 08 · 精确对角化

[↑ 目录](#index) · [English](functions_en.md#ed)

这里使用 $H = (\Omega/2)\sum_i X_i - \delta\sum_i n_i + \sum_{i<j} V_{ij} n_i n_j$。SSE 通过局域相位变换使用负的翻转矩阵元。这个变换保留能谱和占据数观测。ED 基底的格点 1 在最高位，端点整数掩码的格点 1 在最低位。

<a id="api-hamiltonian"></a>

### `Hamiltonian`

在占据数基底下构造稠密哈密顿量，供小系统精确对角化。

```text
Hamiltonian(lat::Lattice, Ω::Real, δ::Real)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 最多 12 个格点的图。格点 1 是基底位串的最高位。 |
| `Ω` | 可正可负的有限横场系数。矩阵中单格点翻转元为 `+Ω/2`。 |
| `δ` | 有限的统一失谐，贡献 `−δ∑ᵢnᵢ`。 |

**返回值与副作用**<br>
返回 `2^L × 2^L` 的 `Float64` 矩阵。对角元还包含每个无序对的 `Vᵢⱼ nᵢnⱼ`。矩阵内存随 `4^L` 增长。

[`src/Lattice.jl · L109`](../src/Lattice.jl#L109) · [English](functions_en.md#api-hamiltonian) · [↑ 本节](#ed) · [↑ 目录](#index)

<a id="api-exact-energy"></a>

### `exact_energy`

用稠密精确对角化核对整条链或整个阵列的能量。

```text
exact_energy(lat::Lattice, Ω::Real, δ::Real; β::Real=Inf)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 最多 12 个格点的相互作用图。 |
| `Ω` | 与 `Hamiltonian` 相同的有限横场系数，允许负值。 |
| `δ` | 有限的统一失谐，与耦合使用同一能量单位。 |
| `β` | 逆温，默认 `Inf` 对应基态。有限时允许 `β≥0`，取 0 时为无限温平均。 |

**返回值与副作用**<br>
返回总能量。需要每格点能量时再除以 `lat.L`。

[`src/Lattice.jl · L140`](../src/Lattice.jl#L140) · [English](functions_en.md#api-exact-energy) · [↑ 本节](#ed) · [↑ 目录](#index)

<a id="renyi"></a>

## 09 · 二阶 Rényi 熵

[↑ 目录](#index) · [English](functions_en.md#renyi)

`renyi2_entropy(model, 4)` 把 4 当作投影幂 `K`。若要前四个格点，请写 `renyi2_entropy(model; A=4)`。若只要第 4 个格点，写 `A=[4]`。

| `method` | 采样与适用范围 | 诊断量 |
| --- | --- | --- |
| [`:dynamic`](#dynamic) | 所有前缀一起采样。`L>64` 时使用基础更新。 | `trips`, `move_rate`, `enhanced` |
| [`:swap`](#swap) | 每个区域长度单独采样，再组合相邻比值。 | `sectors` |
| [`:equilibrium`](#equilibrium) | 各切分使用独立的 λ 窗口。要求 `L≤64`。 | `cuts[j].min_ess_fraction` |
| [`:endpoint`](#endpoint) | 收缩四条不同链的端点。要求 `L≤64`。 | `plugin`, `jackknife_corrected` |

下表解释结果中的 `status`。诊断量随方法而定，空集和全集可直接返回精确结果。有限样本的估计值没有做物理区间裁剪。

| `status` | 含义 |
| --- | --- |
| `:exact` | 空集或全集，纯态熵严格为零。 |
| `:no_overlap` | 未得到有限熵。检查不同链或扇区之间的重叠。 |
| `:outside_physical_range` | 结果超出 `0 ≤ S₂ ≤ min(l,L−l) ln 2`，允许 `10⁻¹²` 的舍入容差。 |
| `:no_error_estimate` | 熵有数值，但标准误无有限估计。 |
| `:weak_signal` | 熵估计值小于或等于两倍标准误。 |
| `:ok` | 通过上述检查。仍需独立检验投影长度与采样收敛性。 |

<a id="api-renyi2-entropy-model"></a>

### `renyi2_entropy` · 从模型采样

从模型启动零温投影采样，计算 `S₂(A) = −ln Tr(ρ_A²)`。只传 `model` 时计算前半链。

```text
renyi2_entropy(
    model::SSEModel;
    K::Integer=2ceil(Int, 12model.shift), A=model.L÷2, kwargs...)
renyi2_entropy(model::SSEModel, K::Integer; A=model.L÷2, kwargs...)
renyi2_entropy(
    model::SSEModel, sites::Union{AbstractVector, Tuple};
    K::Integer=2ceil(Int, 12model.shift), kwargs...)
renyi2_entropy(
    model::SSEModel, K::Integer, A;
    method::Symbol=:dynamic, profile::Bool=false, periodic::Bool=false, runs::Integer=8,
    warmup::Integer=8000, keep::Integer=method == :equilibrium ? 12000 : 48000,
    seed::Integer=rand(UInt32), threaded::Bool=true,
    enhanced::Bool=method == :dynamic && model.L <= 64,
    windows::Union{Nothing, Integer}=nothing, reweight::Symbol=:increment,
    reflect::Bool=method == :endpoint && periodic)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `K` | 投影态 `(S I−H)^K\|+⟩` 的正偶数幂。单串端点法的全长和副本法每条臂的长度都是 `K`。默认 `2ceil(Int,12model.shift)`，应增大 K 检查收敛性。 |
| `A` | 整数 `l` 选前 `l` 个格点，取值 `0:L`。格点集合则按给定顺序使用。默认 `L÷2`。只测第 4 个格点写 `A=[4]`。 |
| `sites` | 按加入顺序指定的一组不同格点，如 `[1,3,5]`。 |
| `method` | `:dynamic` 默认动态 SWAP，`:swap` 固定 SWAP 比值法，`:equilibrium` 平衡增量法，`:endpoint` 四链端点收缩。 |
| `profile` | 默认 `false`，只返回目标切分。`true` 时同时保存按顺序加入格点得到的每个前缀，含空集。 |
| `periodic` | 默认 `false`。均匀环可设为 `true`，启用循环平移。须先自行构造跨边界耦合。 |
| `runs` | 每个扇区或窗口的独立链数，默认 8。副本法至少 2，端点法至少 4，端点法计算标准误至少 5。 |
| `warmup` | 每条链先丢弃的轮数，非负整数，默认 8000。 |
| `keep` | 每条链保留的正整数轮数。`:equilibrium` 默认 12000，其余默认 48000。 |
| `seed` | 非负整数，默认随机抽取 `UInt32`。固定该值可复现各链的随机数分配。 |
| `threaded` | `true` 时可在线程间分配独立任务。设为 `false` 时串行执行。 |
| `enhanced` | 动态法在 `L≤64` 时默认开启，联合更新四臂排列和允许的平移。设为 `false` 使用基础成对平移更新。 |
| `windows` | 仅平衡增量法使用。正整数指定每个切分的窗口数。默认 `nothing` 按长度 `l` 取 `ceil(Int,sqrt(l))`。 |
| `reweight` | 平衡增量法默认用 `:increment` 分窗口做双向重加权。`:wham` 用同一批直方图联合求解窗口归一化。 |
| `reflect` | 仅用于端点法。默认随该方法的 `periodic` 开启。反射平均要求格点逆序后耦合矩阵不变。 |
| `kwargs` | 简写形式向完整签名传递的其余关键字。显式位置参数无需重复传入。 |

**返回值与副作用**<br>
返回命名元组。`S2` 是自然对数熵，`stderr` 为按独立链删样的标准误，`purity` 为纯度，`l` 为区域大小。`method`、`status`、`diagnostics` 记录方法、状态和诊断。`profile=true` 时 `curve[l+1]` 对应长度 `l`，否则 `curve=nothing`。

[`src/entropy.jl · L251`](../src/entropy.jl#L251) · [`src/entropy.jl · L247`](../src/entropy.jl#L247) · [`src/entropy.jl · L249`](../src/entropy.jl#L249) · [`src/entropy.jl · L186`](../src/entropy.jl#L186) · [English](functions_en.md#api-renyi2-entropy-model) · [↑ 本节](#renyi) · [↑ 目录](#index)

<a id="api-renyi2-entropy-saved-endpoints"></a>

### `renyi2_entropy` · 复用端点

复用自由端点计算同一零温纯态的熵。端点频率估计的是振幅。中点位串、热系综组态和已经平均的激发数不能替代这些样本。

```text
renyi2_entropy(
    chains, N::Integer, A;
    profile::Bool=false, periodic::Bool=false, reflect::Bool=periodic,
    seed::Integer=rand(UInt32), method::Symbol=:endpoint)
renyi2_entropy(chains, N::Integer; A=N÷2, kwargs...)
```

| 参数 | 含义 |
| --- | --- |
| `chains` | 至少四条独立链，每条链含同一模型和幂的多个端点。端点可为长度 `N` 的二进制向量、元组，或最低位代表格点 1 的整数。同一条投影串的两个端点归入同一条链。 |
| `N` | 系统格点总数，`1≤N≤64`。此接口中 `A` 的默认值为 `N÷2`。 |
| `A` | 目标区域。传入前缀长度或互异的格点编号序列。 |
| `profile` | 默认 `false`，只返回目标切分。`true` 时同时保存按顺序加入格点得到的每个前缀，含空集。 |
| `periodic` | 默认 `false`。设为 `true` 时对各个端点做独立随机平移，需自行确认平移对称性。 |
| `reflect` | 默认等于 `periodic`。启用时将反射位串也计入同一链的直方图，需自行确认反射对称性。 |
| `seed` | 非负整数，默认随机抽取 `UInt32`。固定该值可复现各链的随机数分配。 |
| `method` | 固定为 `:endpoint`。其他方法需要由模型生成新轨迹。 |
| `kwargs` | 省略第三个位置参数时，转发上述关键字。 |

**返回值与副作用**<br>
返回命名元组。`S2` 是自然对数熵，`stderr` 为按独立链删样的标准误，`purity` 为纯度，`l` 为区域大小。`method`、`status`、`diagnostics` 记录方法、状态和诊断。`profile=true` 时 `curve[l+1]` 对应长度 `l`，否则 `curve=nothing`。 非平凡切分只有四条链时 `stderr=NaN`。

[`src/entropy.jl · L254`](../src/entropy.jl#L254) · [`src/entropy.jl · L263`](../src/entropy.jl#L263) · [English](functions_en.md#api-renyi2-entropy-saved-endpoints) · [↑ 本节](#renyi) · [↑ 目录](#index)

<a id="types"></a>

## 10 · 公开类型与字段

[↑ 目录](#index) · [English](functions_en.md#types)

[`Lattice`](#fields-lattice) · [`SSEModel`](#fields-ssemodel) · [`Operator`](#fields-operator) · [`Cell`](#fields-cell) · [`CellSlice`](#fields-cellslice)

字段列表按结构体的声明顺序排列，仅用来说明存储结构。常规计算请用 [`Lattice(L)`](#api-lattice)、[`SSEModel(lat; …)`](#api-ssemodel) 和[采样器](#step) 构造有效对象。

<a id="kinds"></a>

### `OperatorKind`

[`OperatorKind`](../src/Cell.jl#L1) 是底层类型为 `UInt8` 的枚举。下表给出 `Operator(kind, sites)` 的写法。

| `kind` | `sites` | 作用 |
| --- | --- | --- |
| `Padding` | `(1,1)` | 热系综的空位置，内部常量 [`PAD`](../src/Cell.jl#L8)，不计入展开阶数。 |
| `Site` | `(i,i)` | 权重 `Ω/2` 的单格点恒等算符，计入投影串的 `c.n`。 |
| `Flip` | `(i,i)` | 翻转格点 `i` 的占据，权重 `Ω/2`。 |
| `Bond` | `(i,j)`, `i<j` | 双格点对角算符，按输入占据查权重。 |

<a id="fields-lattice"></a>

### `Lattice` · 字段

格点图的底层表示。通常使用 `Lattice(L)` 创建，避免手动维护冗余信息。

```text
Lattice(
    L::Int, M_ad::Matrix{Int}, M_int::Matrix{Float64}, Nbond::Int,
    bonds::Vector{NTuple{2, Int}})
```

| 字段 | 含义 |
| --- | --- |
| `L` | 格点数。 |
| `M_ad` | `L × L` 对称整数邻接矩阵。登记的边标成 1，对角元为 0。 |
| `M_int` | `L × L` 对称耦合能矩阵，未登记的格点对取 0。 |
| `Nbond` | 已登记的无序格点对数，包含零强度边。 |
| `bonds` | 每条边保存一次，使用 `(i,j)` 且 `i<j`。 |

**对象与用法**<br>
返回可修改的图。直接传入字段会绕过常规建图步骤，使用前可调用 `check(lat)`。

[`src/Lattice.jl · L8`](../src/Lattice.jl#L8) · [English](functions_en.md#fields-lattice) · [↑ 本节](#types) · [↑ 目录](#index)

<a id="fields-ssemodel"></a>

### `SSEModel` · 字段

模型的底层字段。常规计算使用基于 `lat` 的构造器，以保证缓存一致。

```text
SSEModel(
    L::Int, Ω::Float64, δ::Float64, ϵ::Float64, V::Matrix{Float64}, shift::Float64,
    weights::Matrix{Weights}, logweights::Matrix{Weights}, proposals::AliasTable)
```

| 字段 | 含义 |
| --- | --- |
| `L` | 格点总数。 |
| `Ω` | 非负 Rabi 频率。 |
| `δ` | 单格点失谐。 |
| `ϵ` | 对角平移的正则化系数。 |
| `V` | 完整的对称相互作用矩阵副本。 |
| `shift` | 总平移 `L*Ω/2 + ∑ᵢ<ⱼ Cᵢⱼ`。 |
| `weights` | 上三角每个原子对的四个权重，按 `00,01,10,11` 排列。 |
| `logweights` | 对应权重的自然对数，零权重对应 `-Inf`。 |
| `proposals` | 单格点与双格点候选的别名表。 |

**对象与用法**<br>
保留这些缓存。`Weights` 是 `NTuple{4,Float64}` 的内部别名。

[`src/Model.jl · L80`](../src/Model.jl#L80) · [English](functions_en.md#fields-ssemodel) · [↑ 本节](#types) · [↑ 目录](#index)

<a id="fields-operator"></a>

### `Operator` · 字段

记录算符串中的一个不可变事件。

```text
Operator(kind::OperatorKind, sites::NTuple{2, Int})
```

| 字段 | 含义 |
| --- | --- |
| `kind` | 算符种类。占位、单点恒等、单点翻转和双点对角事件分别用 `Padding`、`Site`、`Flip`、`Bond`。 |
| `sites` | 两个从 1 开始的格点编号。键用 `(i,j)` 且 `i < j`，单点事件用 `(i,i)`。内置占位符使用 `(1,1)`。 |

**对象与用法**<br>
返回 `Operator`。格点合法性可用 `check(c)` 核对。

[`src/Cell.jl · L4`](../src/Cell.jl#L4) · [English](functions_en.md#fields-operator) · [↑ 本节](#types) · [↑ 目录](#index)

<a id="fields-cell"></a>

### `Cell` · 字段

保存一条链当前的压缩组态。通常从采样器或观测回调获取。

```text
Cell(model::SSEModel, boundary::B, initial::Vector{Bool}, ops::Vector{Operator}, n::Int)
```

| 字段 | 含义 |
| --- | --- |
| `model` | 提供格点数、耦合和权重表的 `SSEModel`，按只读处理。 |
| `boundary` | 决定虚时间边界和计数含义的 `Thermal` 或 `Projector` 对象。 |
| `initial` | 长度为 `L` 的布尔向量，记录首个算符作用前的占据。 |
| `ops` | 按虚时间排序的 `M` 个算符。投影串长度为正偶数且没有占位符。 |
| `n` | 有限温度时为非占位算符数，投影时为 `Site` 算符数。 |

**对象与用法**<br>
返回可变的 `Cell`。采样器会复用它，需保留组态时用 `copy(c)`。

[`src/Cell.jl · L23`](../src/Cell.jl#L23) · [English](functions_en.md#fields-cell) · [↑ 本节](#types) · [↑ 目录](#index)

<a id="fields-cellslice"></a>

### `CellSlice` · 字段

将一个算符及其前后占据保存为时间切片。

```text
CellSlice(
    kind::OperatorKind, sites::NTuple{2, Int}, in_stat::Vector{Bool},
    out_stat::Vector{Bool}, value::Float64)
```

| 字段 | 含义 |
| --- | --- |
| `kind` | 该位置的算符种类。 |
| `sites` | 该算符涉及的两个格点编号。单点算符的两个编号相同。 |
| `in_stat` | 算符作用前长度为 `L` 的布尔占据向量。 |
| `out_stat` | 算符作用后长度为 `L` 的布尔占据向量。 |
| `value` | 本次作用对应的 SSE 矩阵元权重。 |

**对象与用法**<br>
返回 `CellSlice`。通过 `c[p]` 创建的切片可独立检查和修改占据数组。

[`src/Cell.jl · L88`](../src/Cell.jl#L88) · [English](functions_en.md#fields-cellslice) · [↑ 本节](#types) · [↑ 目录](#index)

<a id="base"></a>

## 11 · 索引、复制与显示

[↑ 目录](#index) · [English](functions_en.md#base)

[`Base.length`](#api-base-length) · [`Base.firstindex`](#api-base-firstindex) · [`Base.lastindex`](#api-base-lastindex) · [`Base.getindex`](#api-base-getindex) · [`Base.copy`](#api-base-copy) · [`Base.getproperty` · Cell](#api-base-getproperty-cell) · [`Base.getproperty` · CellSlice](#api-base-getproperty-cellslice) · [`Base.propertynames` · Cell](#api-base-propertynames-cell) · [`Base.propertynames` · CellSlice](#api-base-propertynames-cellslice) · [`Base.show`](#api-base-show)

<a id="api-base-length"></a>

### `Base.length`

读取算符串的完整长度。

```text
Base.length(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 任一边界条件下的组态。 |

**返回值与副作用**<br>
返回 `length(c.ops)`，等于 `c.M`，包含有限温度串中的占位符。

[`src/Cell.jl · L33`](../src/Cell.jl#L33) · [English](functions_en.md#api-base-length) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-firstindex"></a>

### `Base.firstindex`

确定 `c[begin]` 对应的首个算符位置。

```text
Base.firstindex(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 要索引的 `Cell`。 |

**返回值与副作用**<br>
返回 1。若需要首个算符前的状态，用 `state_at(c, 0)`。

[`src/Cell.jl · L34`](../src/Cell.jl#L34) · [English](functions_en.md#api-base-firstindex) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-lastindex"></a>

### `Base.lastindex`

确定 `c[end]` 对应的最后一个算符位置。

```text
Base.lastindex(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 要索引的 `Cell`。 |

**返回值与副作用**<br>
返回完整串长 `c.M`。

[`src/Cell.jl · L35`](../src/Cell.jl#L35) · [English](functions_en.md#api-base-lastindex) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-getindex"></a>

### `Base.getindex`

通过 `c[p]` 或 `c[r]` 检查一个算符或一段连续算符。

```text
Base.getindex(c::Cell, p::Int)
Base.getindex(c::Cell, r::UnitRange{Int})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 要检查的组态。 |
| `p` | 单个算符位置，范围为 `1:c.M`。 |
| `r` | 另一种调用中的连续整数范围，例如 `2:5`。非空范围须位于串内。 |

**返回值与副作用**<br>
分别返回一个 `CellSlice` 或按顺序排列的切片向量。修改快照的占据不会改变采样器。

[`src/Cell.jl · L114`](../src/Cell.jl#L114) · [`src/Cell.jl · L128`](../src/Cell.jl#L128) · [English](functions_en.md#api-base-getindex) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-copy"></a>

### `Base.copy`

复制组态，便于跨越多次扫描保留一次观测时的数据。

```text
Base.copy(c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 要复制的当前组态。 |

**返回值与副作用**<br>
返回新的 `Cell`。独立复制 `initial` 和 `ops` 数组，仍共享模型和边界对象。

[`src/Cell.jl · L36`](../src/Cell.jl#L36) · [English](functions_en.md#api-base-copy) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-getproperty-cell"></a>

### `Base.getproperty` · Cell

支持用点号访问组态字段及兼容属性。

```text
Base.getproperty(c::Cell, key::Symbol)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 要读取的组态。 |
| `key` | 属性名。`M` 为串长，`L` 为格点数，`type` 为模拟类型，`slices` 为完整时间切片。 |

**返回值与副作用**<br>
返回字段或计算值。`c.type` 是 `"finite-T"` 或 `"zero-T"`。每次读取 `c.slices` 都创建所有切片。

[`src/Cell.jl · L39`](../src/Cell.jl#L39) · [English](functions_en.md#api-base-getproperty-cell) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-getproperty-cellslice"></a>

### `Base.getproperty` · CellSlice

读取切片字段或旧版算符类型字符串。

```text
Base.getproperty(s::CellSlice, key::Symbol)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 要读取的 `CellSlice`。 |
| `key` | 字段名或兼容属性 `:type`。 |

**返回值与副作用**<br>
普通字段返回原值。`s.type` 按 `Padding, Site, Flip, Bond` 顺序返回 `"0,0"`、`"1,a"`、`"-1,a"`、`"1,b"`。

[`src/Cell.jl · L95`](../src/Cell.jl#L95) · [English](functions_en.md#api-base-getproperty-cellslice) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-propertynames-cell"></a>

### `Base.propertynames` · Cell

列出组态支持的属性名。

```text
Base.propertynames(c::Cell, private::Bool=false)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 被查询的组态。 |
| `private` | Julia 的私有属性开关，默认为 `false`。这里两种取值结果相同。 |

**返回值与副作用**<br>
返回字段名及 `M, L, type, slices` 组成的符号元组。

[`src/Cell.jl · L46`](../src/Cell.jl#L46) · [English](functions_en.md#api-base-propertynames-cell) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-propertynames-cellslice"></a>

### `Base.propertynames` · CellSlice

列出时间切片支持的属性。

```text
Base.propertynames(s::CellSlice, private::Bool=false)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 被查询的 `CellSlice`。 |
| `private` | 默认为 `false`，传入 `true` 也返回相同结果。 |

**返回值与副作用**<br>
返回切片字段名和 `:type` 的符号元组。

[`src/Cell.jl · L99`](../src/Cell.jl#L99) · [English](functions_en.md#api-base-propertynames-cellslice) · [↑ 本节](#base) · [↑ 目录](#index)

<a id="api-base-show"></a>

### `Base.show`

输出便于调试的组态摘要。

```text
Base.show(io::IO, c::Cell)
```

| 参数 | 含义 |
| --- | --- |
| `io` | 接收文字的输出流。 |
| `c` | 要显示的组态。 |

**返回值与副作用**<br>
向 `io` 写入模拟类型、`L`、`M` 和计数 `n`，返回 `nothing`。

[`src/Cell.jl · L129`](../src/Cell.jl#L129) · [English](functions_en.md#api-base-show) · [↑ 本节](#base) · [↑ 目录](#index)

## 内部实现

以下名称供阅读和维护源码时查阅。调用未导出的名称需要模块前缀，例如 `RydbergQMC.draw` 或 `RydbergQMC.ReplicaSwap.SwapSampler`。条目中的 `外层函数 → 局部函数` 表示只在外层函数体内可见。字段列表中的类型参数由相应的结构体定义。

旧入口 [FiniteTemperatureSSE.jl](../src/FiniteTemperatureSSE.jl) 和 [ZeroTemperatureSSE.jl](../src/ZeroTemperatureSSE.jl) 加载同一个 [RydbergQMC 模块](../src/RydbergQMC.jl)。新脚本可以直接写 `using RydbergQMC`。

<a id="storage"></a>

## 12 · 采样器与内部类型

[↑ 目录](#index) · [English](functions_en.md#storage)

[`Proposal`](#fn-model-2) · [`AliasTable`](#fn-model-7) · [`Thermal`](#fn-cell-14) · [`Projector`](#fn-cell-17) · [`Sampler`](#fn-updates-3) · [`OccupationPairs`](#fn-observations-12) · [`BlockMoments`](#fn-observations-74) · [`Measurement`](#fn-observations-103)

[`Boundary`](../src/Cell.jl#L13) 是虚时间边界的抽象类型。`Thermal` 使算符串首尾相接，`Projector` 保留两个自由端点。空间边界由格点相互作用图决定。

<a id="fn-model-2"></a>

### `Proposal` · 字段

保存一个对角算符采样候选。

```text
Proposal(sites::NTuple{2, Int}, envelope::Float64)
```

| 字段 | 含义 |
| --- | --- |
| `sites` | `(i,i)` 表示单格点候选，`(i,j)` 表示双格点候选。 |
| `envelope` | 候选权重上界。单格点取 `Ω/2`，双格点取四种占据权重的最大值。 |

**对象与用法**<br>
返回 `Proposal`，不进行随机抽样。

[`src/Model.jl · L2`](../src/Model.jl#L2) · [English](functions_en.md#fn-model-2) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-model-7"></a>

### `AliasTable` · 字段

Walker–Vose 别名表的底层存储结构。

```text
AliasTable(
    items::Vector{Proposal}, prob::Vector{Float64}, alt::Vector{Int}, total::Float64)
```

| 字段 | 含义 |
| --- | --- |
| `items` | 候选 `Proposal` 向量，顺序决定索引。 |
| `prob` | 每个桶选中原候选的条件概率。 |
| `alt` | 未命中原候选时使用的候选索引。 |
| `total` | 所有候选的 `envelope` 之和。 |

**对象与用法**<br>
直接保存这些字段。由 `AliasTable(items)` 构造时会自动填表。

[`src/Model.jl · L7`](../src/Model.jl#L7) · [English](functions_en.md#fn-model-7) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-cell-14"></a>

### `Thermal` · 字段

标记有限温度组态的虚时间周期边界。

```text
Thermal(β::Float64)
```

| 字段 | 含义 |
| --- | --- |
| `β` | 逆温度，以能量的倒数为单位。通常由 `thermal_sampler` 检查为有限正数。 |

**对象与用法**<br>
返回保存 `β` 的 `Thermal` 边界对象。

[`src/Cell.jl · L14`](../src/Cell.jl#L14) · [English](functions_en.md#fn-cell-14) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-cell-17"></a>

### `Projector` · 字段

标记零温投影串的两个自由虚时间端点。

```text
Projector()
```

此类型没有字段。

**对象与用法**<br>
返回无字段的 `Projector` 边界对象。

[`src/Cell.jl · L17`](../src/Cell.jl#L17) · [English](functions_en.md#fn-cell-17) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-updates-3"></a>

### `Sampler` · 字段

将一条蒙特卡洛链的组态、随机数流和可复用的更新缓存放在一起。

```text
Sampler(
    cell::Cell{B}, rng::R, state::Vector{Bool}, events::Vector{Vector{Int}},
    bits::Vector{Int})
```

| 字段 | 含义 |
| --- | --- |
| `cell` | 当前可变的热组态或投影组态。 |
| `rng` | 这条链使用的随机数生成器。 |
| `state` | 长度为 `L` 的布尔工作向量，供对角更新时传播占据。 |
| `events` | 长度为 `L` 的列表集合。第 `i` 项按顺序记录涉及格点 `i` 的非占位算符位置。 |
| `bits` | 长度为 `M` 的整数缓存，仅在键算符位置有效，保存两端占据编码 `0:3`。 |

**对象与用法**<br>
返回 `Sampler`。用 `thermal_sampler` 或 `projector_sampler` 初始化独立链更方便。

[`src/Updates.jl · L3`](../src/Updates.jl#L3) · [English](functions_en.md#fn-updates-3) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-observations-12"></a>

### `OccupationPairs` · 字段

用一个占据向量表示对称的布尔外积，按需计算矩阵元素。

```text
OccupationPairs(occupations::Vector{Bool})
```

| 字段 | 含义 |
| --- | --- |
| `occupations` | 按格点编号排列的长度为 `L` 的 `Vector{Bool}`。直接引用此向量，使用矩阵期间应保持其内容不变。 |

**对象与用法**<br>
返回只读的 `L × L` 惰性矩阵 `OccupationPairs`。底层向量变化时，读出的元素随之变化。用 `Matrix(a)` 可保存独立的稠密矩阵。

[`src/Observations.jl · L12`](../src/Observations.jl#L12) · [English](functions_en.md#fn-observations-12) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-observations-74"></a>

### `BlockMoments` · 字段

用固定大小的不可变记录保存单个标量分量的在线统计量，以首个样本为原点减少大偏移造成的精度损失。

```text
BlockMoments(
    origin::Float64, mean::Float64, m2::Float64, partial::Float64, blockmean::Float64,
    blockm2::Float64)
```

| 字段 | 含义 |
| --- | --- |
| `origin` | 首个样本值。空记录的所有字段均置零。 |
| `mean` | 已纳入样本减去 `origin` 后的均值。 |
| `m2` | 样本相对其均值的离差平方和。 |
| `partial` | 当前未完成块内 `x − origin` 的累积和。 |
| `blockmean` | 各完整块中 `x − origin` 的块均值的平均值。 |
| `blockm2` | 完整块的块均值相对 `blockmean` 的离差平方和。 |

**对象与用法**<br>
返回 `BlockMoments`。样本序号和块长由调用方另行传入。

[`src/Observations.jl · L74`](../src/Observations.jl#L74) · [English](functions_en.md#fn-observations-74) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="fn-observations-103"></a>

### `Measurement` · 字段

为一个标量、向量或矩阵观测量保存样本、在线统计量或两者。命名元组中的各观测量单独存储。

```text
Measurement(
    shape::NTuple{N, Int}, samples::Union{Nothing, Matrix{Float64}},
    moments::Union{Nothing, Array{BlockMoments, N}})
```

| 字段 | 含义 |
| --- | --- |
| `shape` | 单次观测的维度元组。标量为 `()`，向量为 `(L,)`，矩阵为 `(L₁,L₂)`。 |
| `samples` | `Float64` 矩阵，每行一次观测，每列一个按 Julia 列主序展开的分量。仅统计时为 `nothing`。 |
| `moments` | 与 `shape` 同形的 `BlockMoments` 数组，标量使用零维数组。只保留样本时为 `nothing`。 |

**对象与用法**<br>
返回 `Measurement`。记录本身不可变，内部数组由采样循环原地填充。

[`src/Observations.jl · L103`](../src/Observations.jl#L103) · [English](functions_en.md#fn-observations-103) · [↑ 本节](#storage) · [↑ 目录](#index)

<a id="weights"></a>

## 13 · 权重与 Alias 抽样

[↑ 目录](#index) · [English](functions_en.md#weights)

[`_finite_coupling`](#fn-lattice-22) · [`AliasTable`](#fn-model-14) · [`draw`](#fn-model-37) · [`pair_parameters`](#fn-model-44) · [`bond_shift`](#fn-model-52) · [`positive_beta`](#fn-model-131)

[`Weights`](../src/Model.jl#L42) 是按 `00, 01, 10, 11` 排列的四元组。Alias 表构建耗时与候选数成正比。每次抽样只需随机选一个桶，再用一次阈值比较选择原候选或别名，时间复杂度为 `O(1)`。

<a id="fn-lattice-22"></a>

### `_finite_coupling`

把输入的相互作用强度转成包内使用的浮点格式。

```text
_finite_coupling(V::Real)
```

| 参数 | 含义 |
| --- | --- |
| `V` | 以能量为单位的实数，转换后须有限。 |

**返回值与副作用**<br>
返回 `Float64`。遇到无穷大或 NaN 时抛出 `ArgumentError`。

[`src/Lattice.jl · L22`](../src/Lattice.jl#L22) · [English](functions_en.md#fn-lattice-22) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="fn-model-14"></a>

### `AliasTable`

对固定候选集合做线性时间预处理，供每轮多次抽样。

```text
AliasTable(items::Vector{Proposal})
```

| 参数 | 含义 |
| --- | --- |
| `items` | 由模型产生的候选向量。常规路径只加入正上界项，非空时总和须为有限正数。 |

**返回值与副作用**<br>
返回的别名表直接引用 `items`。构表后请勿修改或重排该向量。空向量得到总权重为零的空表，不能从中抽样。

[`src/Model.jl · L14`](../src/Model.jl#L14) · [English](functions_en.md#fn-model-14) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="fn-model-37"></a>

### `draw`

从预建别名表按权重上界抽样。每次只选一个桶并比较一次阈值，耗时为 `O(1)`。

```text
draw(rng, table::AliasTable)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 用于抽桶和比较阈值的随机数生成器。 |
| `table` | 非空且已构造好的 `AliasTable`。 |

**返回值与副作用**<br>
返回一个 `Proposal`。是否接受双格点候选还要检查当前占据。

[`src/Model.jl · L37`](../src/Model.jl#L37) · [English](functions_en.md#fn-model-37) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="fn-model-44"></a>

### `pair_parameters`

把统一失谐平均分配给所有无序格点对，包括未登记的零耦合对。

```text
pair_parameters(lat, δ, ϵ)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 至少两个格点的图。 |
| `δ` | 有限的单格点失谐。 |
| `ϵ` | 非负、有限的对角权重偏移系数。 |

**返回值与副作用**<br>
返回 `(d,e)`，其中 `d=δ/(lat.L-1)`，`e=Float64(ϵ)`。

[`src/Model.jl · L44`](../src/Model.jl#L44) · [English](functions_en.md#fn-model-44) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="fn-model-52"></a>

### `bond_shift`

计算单个原子对的常数平移，使四种对角权重非负。

```text
bond_shift(d, e, v)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 每个原子对分到的失谐 `δ/(L-1)`。 |
| `e` | 正则化系数 `ϵ`。 |
| `v` | 该原子对的耦合能。 |

**返回值与副作用**<br>
令 `b=min(d,2d-v)`，返回 `max(0,-b)+e*abs(b)`。若 `b=0`，增大 `e` 也不会增加该项。

[`src/Model.jl · L52`](../src/Model.jl#L52) · [English](functions_en.md#fn-model-52) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="fn-model-131"></a>

### `positive_beta`

校验有限温度采样与能量换算的逆温。

```text
positive_beta(β)
```

| 参数 | 含义 |
| --- | --- |
| `β` | 要求转换为 `Float64` 后有限且严格大于 0。 |

**返回值与副作用**<br>
返回转换后的逆温，否则抛出 `ArgumentError`。

[`src/Model.jl · L131`](../src/Model.jl#L131) · [English](functions_en.md#fn-model-131) · [↑ 本节](#weights) · [↑ 目录](#index)

<a id="slices"></a>

## 14 · 重建时间切片

[↑ 目录](#index) · [English](functions_en.md#slices)

[`is_endpoint`](#fn-cell-9) · [`code`](#fn-cell-10) · [`weight`](#fn-cell-101) · [`snapshot`](#fn-cell-107) · [`snapshots`](#fn-cell-115)

<a id="fn-cell-9"></a>

### `is_endpoint`

判断事件是否作为世界线线段的端点。

```text
is_endpoint(op)
```

| 参数 | 含义 |
| --- | --- |
| `op` | 要检查的 `Operator`。 |

**返回值与副作用**<br>
仅 `Site` 和 `Flip` 返回 `true`。

[`src/Cell.jl · L9`](../src/Cell.jl#L9) · [English](functions_en.md#fn-cell-9) · [↑ 本节](#slices) · [↑ 目录](#index)

<a id="fn-cell-10"></a>

### `code`

把两个格点的占据编码成键权重表的零基编号。

```text
code(x::Bool, y::Bool)
code(state, i, j)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 第一个格点的布尔占据，作为高位。 |
| `y` | 第二个格点的布尔占据，作为低位。 |
| `state` | 另一种调用方式中，按格点编号排列的布尔占据向量。 |
| `i` | 高位对应的格点编号。 |
| `j` | 低位对应的格点编号。 |

**返回值与副作用**<br>
按 `00, 01, 10, 11` 的顺序返回整数 `0:3`，索引 Julia 权重元组时须加 1。

[`src/Cell.jl · L10`](../src/Cell.jl#L10) · [`src/Cell.jl · L11`](../src/Cell.jl#L11) · [English](functions_en.md#fn-cell-10) · [↑ 本节](#slices) · [↑ 目录](#index)

<a id="fn-cell-101"></a>

### `weight`

计算输入占据下一个算符的 SSE 矩阵元权重。

```text
weight(model, op, x)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 提供 `Ω` 和键权重表的模型。 |
| `op` | 当前算符。 |
| `x` | 该算符作用前的布尔占据向量，按格点编号排列。 |

**返回值与副作用**<br>
占位符返回 1，单点事件返回 `Ω/2`，键事件根据两端占据查表。

[`src/Cell.jl · L101`](../src/Cell.jl#L101) · [English](functions_en.md#fn-cell-101) · [↑ 本节](#slices) · [↑ 目录](#index)

<a id="fn-cell-107"></a>

### `snapshot`

使用已知的输入状态构造单个时间切片。

```text
snapshot(c::Cell, p, before)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 提供模型和算符串的组态。 |
| `p` | 从 1 开始的算符位置，范围为 `1:c.M`。 |
| `before` | 已作用前 `p-1` 个算符的布尔占据向量。 |

**返回值与副作用**<br>
返回 `CellSlice`。输入数组作为 `in_stat` 保存，输出数组由副本更新得到。

[`src/Cell.jl · L107`](../src/Cell.jl#L107) · [English](functions_en.md#fn-cell-107) · [↑ 本节](#slices) · [↑ 目录](#index)

<a id="fn-cell-115"></a>

### `snapshots`

重建连续切片。先定位区间起点，再顺序传播状态。

```text
snapshots(c::Cell, r::UnitRange{Int})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 提供初态和算符的组态。 |
| `r` | 从 1 开始的连续算符位置范围，非空时须位于 `1:c.M`。 |

**返回值与副作用**<br>
返回 `Vector{CellSlice}`，空范围返回空向量。

[`src/Cell.jl · L115`](../src/Cell.jl#L115) · [English](functions_en.md#fn-cell-115) · [↑ 本节](#slices) · [↑ 目录](#index)

<a id="update"></a>

## 15 · 对角更新与世界线更新

[↑ 目录](#index) · [English](functions_en.md#update)

[`make_sampler`](#fn-updates-11) · [`propose_diagonal`](#fn-updates-37) · [`direct_diagonal`](#fn-updates-47) · [`diagonal!` · Sampler{Projector}](#fn-updates-66) · [`diagonal!` · Sampler{Thermal}](#fn-updates-81) · [`diagonal_sweep!`](#fn-updates-101) · [`toggle!`](#fn-updates-123) · [`event_at`](#fn-updates-133) · [`mask`](#fn-updates-134) · [`segment_logratio`](#fn-updates-136) · [`flip_segment!`](#fn-updates-151) · [`attempt!`](#fn-updates-167) · [`line_sweep!`](#fn-updates-177)

[`sweep!`](#api-sweep-mut) 先调用 `diagonal_sweep!` 建立事件列表，再逐格点执行 `line_sweep!`。单独调用内部更新时需要保持事件列表、键编码和实际算符串一致。

<a id="fn-updates-11"></a>

### `make_sampler`

分配一条链的初始组态和各类工作缓存。

```text
make_sampler(model, b, M, rng, initial)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已预计算的 `SSEModel`。 |
| `b` | 由调用者准备的 `Thermal(β)` 或 `Projector()` 边界。 |
| `M` | 正整数串长。投影串由上层构造器另行检查偶数条件。 |
| `rng` | 初始化和后续更新共用的随机数生成器。 |
| `initial` | 含 `model.L` 个可转为布尔值的占据，传 `nothing` 时随机生成各位。 |

**返回值与副作用**<br>
返回新采样器。热组态初始为全占位且 `n=0`，投影组态初始为作用于格点 1 的 `M` 个 `Site` 且 `n=M`。

[`src/Updates.jl · L11`](../src/Updates.jl#L11) · [English](functions_en.md#fn-updates-11) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-37"></a>

### `propose_diagonal`

从别名表抽取候选对角算符，按当前键权重与上界的比值筛选键事件。

```text
propose_diagonal(rng, model, state)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 抽取候选和判定接受的随机数生成器。 |
| `model` | 具有非空提议表和键权重的模型。 |
| `state` | 该位置的输入占据向量。 |

**返回值与副作用**<br>
返回 `Site` 或已接受的 `Bond` 算符，拒绝时返回占位符 `PAD`。

[`src/Updates.jl · L37`](../src/Updates.jl#L37) · [English](functions_en.md#fn-updates-37) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-47"></a>

### `direct_diagonal`

直接累加所有对角权重并抽样，在投影串多次拒绝候选时使用。

```text
direct_diagonal(rng, model, x)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 用于抽取权重区间和单点编号的随机数生成器。 |
| `model` | 提供 `Ω` 和所有双点权重的投影模型。 |
| `x` | 当前输入占据向量，决定每个键的矩阵元。 |

**返回值与副作用**<br>
按与拒绝采样相同的条件分布返回一个 `Site` 或 `Bond` 算符。扫描耗时随格点数平方增长。

[`src/Updates.jl · L47`](../src/Updates.jl#L47) · [English](functions_en.md#fn-updates-47) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-66"></a>

### `diagonal!` · Sampler{Projector}

更新投影串的一个位置。保留 `Flip`，对角事件最多尝试 32 次提议，连续拒绝后直接按权重抽样。

```text
diagonal!(s::Sampler{Projector}, op)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 投影采样器，`s.state` 必须是该位置的输入占据。 |
| `op` | 该位置当前的算符。 |

**返回值与副作用**<br>
同步调整 `s.cell.n` 中的 `Site` 计数，返回应由调用者写回算符串的算符。

[`src/Updates.jl · L66`](../src/Updates.jl#L66) · [English](functions_en.md#fn-updates-66) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-81"></a>

### `diagonal!` · Sampler{Thermal}

在有限温度串的一个位置尝试插入或移除对角事件。正反向均使用 `7/8` 的尝试因子，保留 `Flip`。

```text
diagonal!(s::Sampler{Thermal}, op)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 热采样器，提供当前输入占据、逆温度、展开阶数和提议表。 |
| `op` | 当前位置的占位符、对角算符或翻转算符。 |

**返回值与副作用**<br>
更新非占位计数 `s.cell.n`，返回应由调用者写回的算符。

[`src/Updates.jl · L81`](../src/Updates.jl#L81) · [English](functions_en.md#fn-updates-81) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-101"></a>

### `diagonal_sweep!`

从 `c.initial` 开始，沿算符串完成一遍对角更新，同时传播占据。

```text
diagonal_sweep!(s::Sampler)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 要推进的热采样器或投影采样器。 |

**返回值与副作用**<br>
就地更新算符和计数，重建 `events`、键位置的 `bits`，并将传播后的占据留在 `state`。返回 `nothing`。

[`src/Updates.jl · L101`](../src/Updates.jl#L101) · [English](functions_en.md#fn-updates-101) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-123"></a>

### `toggle!`

在线段翻转时将端点算符在 `Site` 与 `Flip` 之间切换。

```text
toggle!(c, p)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 将被修改的组态。 |
| `p` | 须指向 `Site` 或 `Flip` 的算符串位置。 |

**返回值与副作用**<br>
替换 `c.ops[p]` 并返回新算符。投影组态还同步更新 `Site` 计数。

[`src/Updates.jl · L123`](../src/Updates.jl#L123) · [English](functions_en.md#fn-updates-123) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-133"></a>

### `event_at`

从一个格点的事件列表中定位算符，允许热边界区间绕回一次。

```text
event_at(list, k)
```

| 参数 | 含义 |
| --- | --- |
| `list` | 该格点按时间排序的非占位事件位置列表。 |
| `k` | 列表中的一基下标，范围为 `1:2length(list)`，后半段对应绕回后的下标。 |

**返回值与副作用**<br>
返回该事件在完整算符串中的位置。

[`src/Updates.jl · L133`](../src/Updates.jl#L133) · [English](functions_en.md#fn-updates-133) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-134"></a>

### `mask`

选择翻转某个格点时应切换的键占据位。

```text
mask(op, site)
```

| 参数 | 含义 |
| --- | --- |
| `op` | 连接两个格点的 `Bond` 算符。 |
| `site` | 该键的一个端点格点编号。 |

**返回值与副作用**<br>
第一端返回 2，第二端返回 1。与当前键编码做异或即可切换相应位。

[`src/Updates.jl · L134`](../src/Updates.jl#L134) · [English](functions_en.md#fn-updates-134) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-136"></a>

### `segment_logratio`

计算翻转一段世界线后的键权重比的自然对数，无需实际改动组态。

```text
segment_logratio(s, site, lo, hi)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 对角扫描后已备好事件和键编码的采样器。 |
| `site` | 待翻转线段所在的格点。 |
| `lo` | 线段内首个键事件在 `s.events[site]` 中的下标。 |
| `hi` | 最后一个键事件的列表下标，包含该项。热边界允许绕回一次，`lo > hi` 表示空区间。 |

**返回值与副作用**<br>
返回各键 `log(w_new) − log(w_old)` 之和。空区间返回 0，出现零候选权重时返回 `-Inf`。

[`src/Updates.jl · L136`](../src/Updates.jl#L136) · [English](functions_en.md#fn-updates-136) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-151"></a>

### `flip_segment!`

执行已接受的线段翻转，同时维护键占据和端点算符。

```text
flip_segment!(s, site, lo, hi, left, right, touches_initial)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 将被修改的采样器，事件列表和键编码须与当前组态一致。 |
| `site` | 被翻转的格点编号。 |
| `lo` | 该格点事件列表中首个待更新的键下标。 |
| `hi` | 末个键的列表下标，含该项。允许空区间或一次热边界绕回。 |
| `left` | 左端点在完整算符串中的位置，0 表示没有该端点。 |
| `right` | 右端点在完整算符串中的位置，0 表示没有该端点。 |
| `touches_initial` | 线段是否包含初态。为真时也翻转 `s.cell.initial[site]`。 |

**返回值与副作用**<br>
就地更新键缓存，切换不同的非零端点，按需更改初态与投影计数。若两端相同，端点变化互相抵消。返回 `nothing`。

[`src/Updates.jl · L151`](../src/Updates.jl#L151) · [English](functions_en.md#fn-updates-151) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-167"></a>

### `attempt!`

以 1/2 的概率提出翻转，再按 Metropolis 概率 `min(1, exp(logratio))` 接受。

```text
attempt!(s, site, lo, hi, left, right, touches_initial)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 提供随机数流、组态和缓存的采样器。 |
| `site` | 待更新线段对应的格点。 |
| `lo` | 在该格点事件列表中开始计算键权重的下标。 |
| `hi` | 末个键的列表下标，含该项。空区间的权重比为 1。 |
| `left` | 左端点在算符串中的位置，缺失时用 0。 |
| `right` | 右端点在算符串中的位置，缺失时用 0。 |
| `touches_initial` | 接受时是否还要翻转初态中的该格点。 |

**返回值与副作用**<br>
仅在接受时调用 `flip_segment!` 改变组态。无论是否接受都返回 `nothing`。

[`src/Updates.jl · L167`](../src/Updates.jl#L167) · [English](functions_en.md#fn-updates-167) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="fn-updates-177"></a>

### `line_sweep!`

按单点端点事件划分一个格点的世界线，对每个线段尝试翻转。

```text
line_sweep!(s, site)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 已完成对角扫描的采样器。热组态首尾相连，投影组态的两端自由。 |
| `site` | 本次扫描的格点编号，范围为 `1:s.cell.L`。 |

**返回值与副作用**<br>
按接受结果就地更新组态和键缓存。没有端点时把整条线作为一段。返回 `nothing`。

[`src/Updates.jl · L177`](../src/Updates.jl#L177) · [English](functions_en.md#fn-updates-177) · [↑ 本节](#update) · [↑ 目录](#index)

<a id="loop"></a>

## 16 · 运行、测量与校验

[↑ 目录](#index) · [English](functions_en.md#loop)

[`sampling_int`](#fn-sampling-1) · [`run_chain`](#fn-sampling-8) · [`_checked_statistic`](#fn-analysis-2) · [`collect_measurements!`](#fn-sampling-39) · [`block_diagnostics`](#fn-analysis-70) · [`_occupation_slice`](#fn-observations-4) · [`Base.size`](#fn-observations-15) · [`Base.getindex`](#fn-observations-16) · [`_occupations`](#fn-observations-32) · [`prepare_observer`](#fn-observations-46) · [`accumulate_block`](#fn-observations-83) · [`make_output`](#fn-observations-109) · [`record_component!`](#fn-observations-122) · [`measure!`](#fn-observations-138) · [`sample_traces`](#fn-observations-159) · [`component_stats`](#fn-observations-164) · [`measurement_stats`](#fn-observations-174) · [`finish_output`](#fn-observations-187)

<a id="fn-sampling-1"></a>

### `sampling_int`

读取并校验采样选项中的整数。

```text
sampling_int(p, key, default, minimum)
```

| 参数 | 含义 |
| --- | --- |
| `p` | 存放参数的命名元组等对象，须支持 `get`。 |
| `key` | 要读取的字段名，如 `:warmup`。 |
| `default` | 缺少字段时的替代值。传入 `nothing` 使缺少该字段时报错。 |
| `minimum` | 允许的最小值，含边界。 |

**返回值与副作用**<br>
返回 `Int`。布尔值、小于下界的值和非整数都不接受。

[`src/Sampling.jl · L1`](../src/Sampling.jl#L1) · [English](functions_en.md#fn-sampling-1) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-sampling-8"></a>

### `run_chain`

从已有采样器的当前状态继续推进一条链，依次完成热化、抽稀、观测和诊断。

```text
run_chain(
    s, params, observe::F;
    copy_cell::Bool=false, check_every::Integer=0, cutoff::Symbol=:warn,
    return_info::Bool=false, output::Symbol=:samples, blocksize=nothing) where F
```

| 参数 | 含义 |
| --- | --- |
| `s` | 已初始化的热系综或投影采样器，将在原地更新。 |
| `params` | 采样计划的命名元组。算符串长度已由 `s` 决定。 |
| `params.Niter` | 必填正整数，热化和抽稀之后保留的测量行数。 |
| `params.warmup` | 非负整数，开始测量前丢弃的 sweep 数，默认 0。 |
| `params.thin` | 每保留一行前推进的 sweep 数，正整数，默认 1。总轮数为 `warmup + thin*Niter`。 |
| `observe` | 每次保留样本时调用一次 `f(c)`，可返回实标量、向量、矩阵或由这些组成的嵌套命名元组。形状、字段名及顺序必须固定。若直接传回调元组或向量，各回调都须返回标量。 |
| `output` | `:samples`（默认）保存完整样本，`:stats` 只保留在线统计，`:both` 返回同一条链的 `(; samples, stats)`。 |
| `blocksize` | 统计模式下每个完整块的记录数，`nothing` 表示取 `isqrt(params.Niter)`。须为正整数，至少能分两块。`:samples` 忽略此选项。 |
| `copy_cell` | 默认 `false`，回调借用当前组态。设为 `true` 时每条测量先复制可变状态，各观测共享这一份副本。 |
| `check_every` | 一致性检查的间隔，单位为 sweep，含热化期。非负整数，默认 0 关闭。 |
| `cutoff` | 有限温度下，热化后峰值阶数达到 `0.95M` 时用 `:warn` 提示、`:error` 报错或 `:ignore` 忽略。默认 `:warn`。投影采样不会触发此检查。 |
| `return_info` | 默认 `false`。设为 `true` 时将数据和采样诊断一起返回。 |

**返回值与副作用**<br>
`:samples` 返回以 `Niter` 为第一维的 `Float64` 数组，命名元组逐字段保存。回调集合每个函数占一列。`:stats` 逐分量返回 `mean`、`std`、`stderr`、`tau_int`、`ess` 及整条链的 `nblocks`、`blocksize`、`used`、`discarded`。不完整尾块仅从统计中剔除。`return_info=true` 时所选结果放在 `data`，另有 `warmup`、`thin`、`sweeps`、`peak_count` 和 `near_cutoff`。峰值涵盖热化后的所有轮次。

[`src/Sampling.jl · L8`](../src/Sampling.jl#L8) · [English](functions_en.md#fn-sampling-8) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-analysis-2"></a>

### `_checked_statistic`

检查统计变换能否作用于当前均值。

```text
_checked_statistic(transform, x)
```

| 参数 | 含义 |
| --- | --- |
| `transform` | 实数均值到实数统计量的映射。 |
| `x` | 全部保留样本的均值或删去一块后的均值。 |

**返回值与副作用**<br>
返回有限的 `Float64`，变换结果为非实数或非有限值时抛出异常。

[`src/Analysis.jl · L2`](../src/Analysis.jl#L2) · [English](functions_en.md#fn-analysis-2) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-sampling-39"></a>

### `collect_measurements!`

执行热化和抽稀，首条保留记录决定输出布局。即使选择 `:both` 也只为每条记录调用一次观测回调。

```text
collect_measurements!(
    s, observer::F, n, warmup, thin, total, copy_cell, check_every, output, b) where F
```

| 参数 | 含义 |
| --- | --- |
| `s` | 当前采样器，原地推进。 |
| `observer` | `prepare_observer` 返回的单一可调用对象，接受当前组态。 |
| `n` | 热化抽稀后要记录的样本数。 |
| `warmup` | 开始记录前丢弃的扫描次数。 |
| `thin` | 每次记录前推进的扫描次数。 |
| `total` | 总扫描次数 `warmup + n*thin`。 |
| `copy_cell` | 默认 `false`，回调借用当前组态。设为 `true` 时每条测量先复制可变状态，各观测共享这一份副本。 |
| `check_every` | 一致性检查的间隔，单位为 sweep，含热化期。非负整数，默认 0 关闭。 |
| `output` | `:samples`（默认）保存完整样本，`:stats` 只保留在线统计，`:both` 返回同一条链的 `(; samples, stats)`。 |
| `b` | 只存样本时为 0。否则为已校验的块长。 |

**返回值与副作用**<br>
返回 `(结果, 峰值计数)`。首次测量前不调用回调。

[`src/Sampling.jl · L39`](../src/Sampling.jl#L39) · [English](functions_en.md#fn-sampling-39) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-analysis-70"></a>

### `block_diagnostics`

从原始样本与块均值的方差估计积分自相关时间和有效样本数。

```text
block_diagnostics(rawvar, blockvar, used, b)
```

| 参数 | 含义 |
| --- | --- |
| `rawvar` | 完整块中全部观测值的样本方差。 |
| `blockvar` | 各个完整块的均值之间的样本方差。 |
| `used` | 参与统计的记录总数。 |
| `b` | 每个等长块包含的记录数。 |

**返回值与副作用**<br>
返回 `(tau_int, ess)`。`tau_int=b*blockvar/(2*rawvar)`，`ess=used/(2*tau_int)`。原始方差为零时两项均为 `NaN`，只有块方差为零时返回 `(0, NaN)`。

[`src/Analysis.jl · L70`](../src/Analysis.jl#L70) · [English](functions_en.md#fn-analysis-70) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-4"></a>

### `_occupation_slice`

根据虚时间边界选择测量占据的时间切片。

```text
_occupation_slice(c::Cell{Thermal})
_occupation_slice(c::Cell{Projector})
```

| 参数 | 含义 |
| --- | --- |
| `c` | 有限温度的 `Cell{Thermal}` 或具有偶数串长的 `Cell{Projector}`。 |

**返回值与副作用**<br>
返回测量前已作用的算符数。热组态取 0，投影组态取 `c.M÷2`。

[`src/Observations.jl · L4`](../src/Observations.jl#L4) · [`src/Observations.jl · L5`](../src/Observations.jl#L5) · [English](functions_en.md#fn-observations-4) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-15"></a>

### `Base.size`

查询惰性占据乘积矩阵的形状。

```text
Base.size(a::OccupationPairs)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 以长度为 `L` 的占据向量为底层存储的 `OccupationPairs`。 |

**返回值与副作用**<br>
返回 `(L, L)`，无需计算任何矩阵元素。

[`src/Observations.jl · L15`](../src/Observations.jl#L15) · [English](functions_en.md#fn-observations-15) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-16"></a>

### `Base.getindex`

通过 `a[i,j]` 按需读取同一组态中的占据乘积。

```text
Base.getindex(a::OccupationPairs, i::Int, j::Int)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 待索引的只读 `OccupationPairs` 矩阵。 |
| `i` | 行对应的格点编号，范围为 `1:size(a,1)`。 |
| `j` | 列对应的格点编号，范围为 `1:size(a,2)`。 |

**返回值与副作用**<br>
返回 `Bool`，两个格点都激发时为真。对角元等于该格点自身的占据。

[`src/Observations.jl · L16`](../src/Observations.jl#L16) · [English](functions_en.md#fn-observations-16) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-32"></a>

### `_occupations`

从同一个布尔向量组装三种占据观测量。

```text
_occupations(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 非空的 `Vector{Bool}`，按格点编号排列。可能是下一次观测将覆盖的工作缓冲区。 |

**返回值与副作用**<br>
返回命名元组。`n` 为此刻的激发比例，`n_i` 直接引用 `x`，`n_in_j` 为共享 `x` 的惰性外积。两者都按只读处理。

[`src/Observations.jl · L32`](../src/Observations.jl#L32) · [English](functions_en.md#fn-observations-32) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-46"></a>

### `prepare_observer`

为一条链准备观测回调，复用该链独有的临时存储。

```text
prepare_observer(observe, c)
```

| 参数 | 含义 |
| --- | --- |
| `observe` | 单个观测函数，或由返回实标量的函数组成的非空元组或向量。多种数组观测量可由单个函数以命名元组返回。 |
| `c` | 提供占据缓冲区大小和元素类型的初始组态。准备阶段不调用观测函数。 |

**返回值与副作用**<br>
对函数集合返回复用 `Float64` 行向量的闭包。单独传入 `occupation_observables`、`n_i` 或 `n_in_j` 时，闭包复用布尔向量。采样器在下次覆盖前读完结果。投影链单独使用 `n` 或 `density` 时也复用缓冲区。其余单个回调原样返回。

[`src/Observations.jl · L46`](../src/Observations.jl#L46) · [English](functions_en.md#fn-observations-46) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-83"></a>

### `accumulate_block`

用在线均值和离差平方和递推式加入一个标量样本，每完成一块再更新块均值的统计量。

```text
accumulate_block(a::BlockMoments, x, k, b)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 前 `k-1` 个样本的 `BlockMoments`。第一次使用全零记录。 |
| `x` | 当前分量的新样本值，应为有限实数。 |
| `k` | 从 1 开始、逐次加 1 的样本编号。 |
| `b` | 每个完整块的样本数，取固定正整数。 |

**返回值与副作用**<br>
返回新的 `BlockMoments`，保留原记录。每当 `k % b == 0` 时将 `partial` 清零。

[`src/Observations.jl · L83`](../src/Observations.jl#L83) · [English](functions_en.md#fn-observations-83) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-109"></a>

### `make_output`

根据第一个保留样本的形状和字段分配输出存储。

```text
make_output(value, rows, b)
```

| 参数 | 含义 |
| --- | --- |
| `value` | 实标量、向量、矩阵或由这些量组成的非空命名元组，可嵌套。后续观测须保持形状和字段顺序。 |
| `rows` | 原始样本行数。`output=:stats` 时为 0，其余模式为 `params.Niter`。 |
| `b` | 在线统计的正整数块长。仅保存样本时为 0。 |

**返回值与副作用**<br>
返回 `Measurement` 或保留原字段结构的命名元组。统计记录初始为零，样本存储尚未填充。首个样本也需由 `measure!` 写入。

[`src/Observations.jl · L109`](../src/Observations.jl#L109) · [English](functions_en.md#fn-observations-109) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-122"></a>

### `record_component!`

记录一次观测中的单个实数分量，按输出模式更新原始样本和在线统计量。

```text
record_component!(out, k, j, x, b, used)
```

| 参数 | 含义 |
| --- | --- |
| `out` | 当前标量或数组对应的 `Measurement`。 |
| `k` | 从 1 开始的保留样本序号。 |
| `j` | 按 Julia 列主序展开的分量编号，从 1 开始。标量固定为 1。 |
| `x` | 可转换为 `Float64` 的实数。启用统计时，转换后须有限，尾块中的样本也会检查。 |
| `b` | 统计块长。关闭统计时为 0。 |
| `used` | 完整块覆盖的样本总数。仅保存样本时为 0。 |

**返回值与副作用**<br>
启用样本存储时写入 `out.samples[k,j]`。启用统计且 `k ≤ used` 时更新 `out.moments[j]`。返回 `nothing`。

[`src/Observations.jl · L122`](../src/Observations.jl#L122) · [English](functions_en.md#fn-observations-122) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-138"></a>

### `measure!`

检查并记录一次回调的完整返回值。命名元组按字段递归处理。

```text
measure!(out::Measurement, k, value, b, used)
measure!(out::NamedTuple, k, value, b, used)
```

| 参数 | 含义 |
| --- | --- |
| `out` | 由 `make_output` 创建的 `Measurement` 或对应的嵌套命名元组。 |
| `k` | 当前保留样本序号，从 1 开始。 |
| `value` | 本次观测值。各标量和数组须与初次观测同形，命名元组的字段名及顺序须保持不变。 |
| `b` | 每个统计块的样本数。仅保存样本时为 0。 |
| `used` | 用于统计的完整块样本总数。关闭统计时为 0。 |

**返回值与副作用**<br>
逐分量写入 `out` 并返回 `nothing`。回调可在下次调用时复用本次返回的缓冲区。

[`src/Observations.jl · L138`](../src/Observations.jl#L138) · [`src/Observations.jl · L152`](../src/Observations.jl#L152) · [English](functions_en.md#fn-observations-138) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-159"></a>

### `sample_traces`

把内部按列展开的样本恢复为以样本为第一维的数组。

```text
sample_traces(out)
```

| 参数 | 含义 |
| --- | --- |
| `out` | 已填满原始样本的 `Measurement` 或相应的命名元组，适用于 `:samples` 和 `:both`。 |

**返回值与副作用**<br>
返回与样本存储共享数据的 `Float64` 数组或同字段命名元组。每个数组形状为 `(Niter, shape...)`，保留末尾不足一块的样本。

[`src/Observations.jl · L159`](../src/Observations.jl#L159) · [English](functions_en.md#fn-observations-159) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-164"></a>

### `component_stats`

由完整块内的单分量统计记录计算均值、样本波动、均值误差和自相关诊断。

```text
component_stats(a::BlockMoments, used, b)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 该分量的 `BlockMoments`，只累计完整块中的样本。 |
| `used` | 参与统计的样本数，须为 `b` 的整数倍且不少于 `2b`。 |
| `b` | 每块的样本数，取正整数。完整块数 `B = used ÷ b`。 |

**返回值与副作用**<br>
返回 `mean`、`std`、`stderr`、`tau_int` 和 `ess`。`std` 是原始样本标准差，方差分母为 `used−1`。`stderr` 是块均值的样本标准差除以 `√B`。`tau_int` 用保留样本间隔计时，`ess` 为有效样本数。常量序列的后两项为 `NaN`。

[`src/Observations.jl · L164`](../src/Observations.jl#L164) · [English](functions_en.md#fn-observations-164) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-174"></a>

### `measurement_stats`

逐分量汇总在线统计量，保留单次观测的形状与嵌套字段。

```text
measurement_stats(out, used, b)
```

| 参数 | 含义 |
| --- | --- |
| `out` | 含在线统计记录的 `Measurement` 或相应的命名元组。 |
| `used` | 所有分量共同使用的完整块样本总数。 |
| `b` | 正整数块长，至少需要两个完整块。 |

**返回值与副作用**<br>
返回以 `mean`、`std`、`stderr`、`tau_int`、`ess` 为顶层字段的命名元组。例如 `r.mean.n_i` 是格点均值向量，`r.stderr.n_in_j` 是未连通关联的逐元素标准误。

[`src/Observations.jl · L174`](../src/Observations.jl#L174) · [English](functions_en.md#fn-observations-174) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="fn-observations-187"></a>

### `finish_output`

按所选输出模式整理单条链的结果，并为统计量附加分块信息。

```text
finish_output(out, output, total, used, b)
```

| 参数 | 含义 |
| --- | --- |
| `out` | 采样结束后已填充的 `Measurement` 或命名元组。 |
| `output` | 已校验的输出模式。`:samples` 保存原始样本，`:stats` 仅返回在线统计，`:both` 同时返回两者。 |
| `total` | 预热和抽稀后保留的样本总数 `params.Niter`。 |
| `used` | 用于统计的样本数 `total − total % b`。仅保留样本时为 0。 |
| `b` | 在线统计的块长。仅保留样本时为 0。 |

**返回值与副作用**<br>
分别返回全部样本、统计结果或含 `samples` 和 `stats` 的命名元组。统计结果另含 `blocksize`、`nblocks`、`used` 和 `discarded`。末尾不完整块只从统计中剔除，原始样本始终保留全部 `total` 行。

[`src/Observations.jl · L187`](../src/Observations.jl#L187) · [English](functions_en.md#fn-observations-187) · [↑ 本节](#loop) · [↑ 目录](#index)

<a id="wrapper"></a>

## 17 · 熵计算的调度与结果

[↑ 目录](#index) · [English](functions_en.md#wrapper)

[`_entropy_sites`](#fn-entropy-8) · [`_check_entropy_symmetry`](#fn-entropy-27) · [`_entropy_order`](#fn-entropy-40) · [`_entropy_runs`](#fn-entropy-55) · [`_entropy_start`](#fn-entropy-65) · [`_entropy_row`](#fn-entropy-73) · [`_entropy_result`](#fn-entropy-81) · [`_entropy_endpoint`](#fn-entropy-85) · [`_entropy_dynamic`](#fn-entropy-95) · [`_entropy_swap`](#fn-entropy-108) · [`_entropy_increment`](#fn-entropy-122) · [`_entropy_increment → nw`](#fn-entropy-124)

<a id="fn-entropy-8"></a>

### `_entropy_sites`

将区域参数转换为副本采样的格点顺序。

```text
_entropy_sites(A, n)
```

| 参数 | 含义 |
| --- | --- |
| `A` | 整数 `l` 选前 `l` 个格点，取值 `0:L`。格点集合则按给定顺序使用。默认 `L÷2`。只测第 4 个格点写 `A=[4]`。 |
| `n` | 系统的格点总数。 |

**返回值与副作用**<br>
返回整数向量。拒绝布尔索引、重复或越界的编号。

[`src/entropy.jl · L8`](../src/entropy.jl#L8) · [English](functions_en.md#fn-entropy-8) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-27"></a>

### `_check_entropy_symmetry`

在启动并行任务前核验指定对称性。

```text
_check_entropy_symmetry(model, periodic, reflect)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `periodic` | 默认 `false`。均匀环可设为 `true`，启用循环平移。须先自行构造跨边界耦合。 |
| `reflect` | 是否检查反射对称性。 |

**返回值与副作用**<br>
通过时返回 `nothing`。若相应耦合不完全相等，抛出 `ArgumentError`。

[`src/entropy.jl · L27`](../src/entropy.jl#L27) · [English](functions_en.md#fn-entropy-27) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-40"></a>

### `_entropy_order`

把目标格点依次移到编号最前面，供只处理前缀的测量核使用。

```text
_entropy_order(model, sites, periodic)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `sites` | 按加入顺序指定的一组不同格点，如 `[1,3,5]`。 |
| `periodic` | 默认 `false`。均匀环可设为 `true`，启用循环平移。须先自行构造跨边界耦合。 |

**返回值与副作用**<br>
原前缀和等价的环上平移复用模型。其他情况返回重排后的新模型与 `false`，关闭平移优化。

[`src/entropy.jl · L40`](../src/entropy.jl#L40) · [English](functions_en.md#fn-entropy-40) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-55"></a>

### `_entropy_runs`

为独立的蒙卡任务分配执行方式。

```text
_entropy_runs(f, jobs, threaded)
```

| 参数 | 含义 |
| --- | --- |
| `f` | 以任务编号为参数的回调。应写入各自独立的输出位置。 |
| `jobs` | 任务数，编号 `1:jobs`。 |
| `threaded` | `true` 时可在线程间分配独立任务。设为 `false` 时串行执行。 |

**返回值与副作用**<br>
并行或顺序执行全部回调，结果由回调保存，返回 `nothing`。

[`src/entropy.jl · L55`](../src/entropy.jl#L55) · [English](functions_en.md#fn-entropy-55) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-65"></a>

### `_entropy_start`

为不同独立链安排不同的副本初态。

```text
_entropy_start(n, run)
```

| 参数 | 含义 |
| --- | --- |
| `n` | 系统的格点总数。 |
| `run` | 从 1 开始的链编号，四条链为一个循环。 |

**返回值与副作用**<br>
依次返回 `nothing`（随机）、相同的奇位交错态、两条全空态、方向相反的交错态。

[`src/entropy.jl · L65`](../src/entropy.jl#L65) · [English](functions_en.md#fn-entropy-65) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-73"></a>

### `_entropy_row`

把某个切分的估计值转换为统一结果，标注数值状态。

```text
_entropy_row(l, n, s, se)
```

| 参数 | 含义 |
| --- | --- |
| `l` | 区域的格点数。 |
| `n` | 系统的格点总数。 |
| `s` | 原始二阶 Rényi 熵估计。 |
| `se` | 该估计的统计标准误。 |

**返回值与副作用**<br>
返回 `(l,S2,stderr,purity,status)`。空集和全集精确为零熵，其余切分保留未裁剪估计。

[`src/entropy.jl · L73`](../src/entropy.jl#L73) · [English](functions_en.md#fn-entropy-73) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-81"></a>

### `_entropy_result`

把目标切分和可选曲线封装为公共返回值。

```text
_entropy_result(method, rows, profile, diagnostics)
```

| 参数 | 含义 |
| --- | --- |
| `method` | 估计方法的符号名。 |
| `rows` | 切分记录的非空序列，最后一行为请求的区域。 |
| `profile` | 默认 `false`，只返回目标切分。`true` 时同时保存按顺序加入格点得到的每个前缀，含空集。 |
| `diagnostics` | 采样设置及该算法的诊断量。 |

**返回值与副作用**<br>
返回命名元组。`S2` 是自然对数熵，`stderr` 为按独立链删样的标准误，`purity` 为纯度，`l` 为区域大小。`method`、`status`、`diagnostics` 记录方法、状态和诊断。`profile=true` 时 `curve[l+1]` 对应长度 `l`，否则 `curve=nothing`。

[`src/entropy.jl · L81`](../src/entropy.jl#L81) · [English](functions_en.md#fn-entropy-81) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-85"></a>

### `_entropy_endpoint`

对已经规范化的端点集合做交叉收缩。

```text
_entropy_endpoint(ensemble, sites, profile, info)
```

| 参数 | 含义 |
| --- | --- |
| `ensemble` | `Endpoint.ensemble` 生成的各链频率集合。 |
| `sites` | 按加入顺序指定的一组不同格点，如 `[1,3,5]`。 |
| `profile` | 默认 `false`，只返回目标切分。`true` 时同时保存按顺序加入格点得到的每个前缀，含空集。 |
| `info` | 已记录的链数、随机种子及对称性等设置。 |

**返回值与副作用**<br>
返回标准熵结果。诊断另含合并直方图直接代入值 `plugin` 和删链修正值 `jackknife_corrected`。

[`src/entropy.jl · L85`](../src/entropy.jl#L85) · [English](functions_en.md#fn-entropy-85) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-95"></a>

### `_entropy_dynamic`

在同一扩展系综里累计所有前缀的条件概率。

```text
_entropy_dynamic(model, m, cfg, threaded, enhanced)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `m` | 最大的非平凡前缀长度。 |
| `cfg` | 采样设置命名元组。`K` 是单臂幂，`runs` 是每组链数，`warmup` 和 `keep` 是每链热化和保留轮数，`seed` 是基础种子，`periodic` 控制平移。 |
| `threaded` | `true` 时可在线程间分配独立任务。设为 `false` 时串行执行。 |
| `enhanced` | 动态法在 `L≤64` 时默认开启，联合更新四臂排列和允许的平移。设为 `false` 使用基础成对平移更新。 |

**返回值与副作用**<br>
返回各切分结果和诊断。`trips` 记录各链 `0→m→0` 的往返次数，`move_rate` 为长度改变的轮次占比。

[`src/entropy.jl · L95`](../src/entropy.jl#L95) · [English](functions_en.md#fn-entropy-95) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-108"></a>

### `_entropy_swap`

为每个前缀大小独立采样，合并前向与后向比值。

```text
_entropy_swap(model, m, cfg, threaded)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `m` | 最大的非平凡前缀长度。 |
| `cfg` | 采样设置命名元组。`K` 是单臂幂，`runs` 是每组链数，`warmup` 和 `keep` 是每链热化和保留轮数，`seed` 是基础种子，`periodic` 控制平移。 |
| `threaded` | `true` 时可在线程间分配独立任务。设为 `false` 时串行执行。 |

**返回值与副作用**<br>
返回整条曲线和扇区数 `sectors=m+1`。

[`src/entropy.jl · L108`](../src/entropy.jl#L108) · [English](functions_en.md#fn-entropy-108) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-122"></a>

### `_entropy_increment`

对单个切分运行各个平衡窗口，合并直方图并估计误差。

```text
_entropy_increment(model, l, cfg, threaded, windows, reweight)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 已构造的 `SSEModel`，零温投影要求 `Ω>0`。 |
| `l` | 目标非平凡切分的大小。 |
| `cfg` | 采样设置命名元组。`K` 是单臂幂，`runs` 是每组链数，`warmup` 和 `keep` 是每链热化和保留轮数，`seed` 是基础种子，`periodic` 控制平移。 |
| `threaded` | `true` 时可在线程间分配独立任务。设为 `false` 时串行执行。 |
| `windows` | 仅平衡增量法使用。正整数指定每个切分的窗口数。默认 `nothing` 按长度 `l` 取 `ceil(Int,sqrt(l))`。 |
| `reweight` | 平衡增量法默认用 `:increment` 分窗口做双向重加权。`:wham` 用同一批直方图联合求解窗口归一化。 |

**返回值与副作用**<br>
返回该切分的结果与窗口数、重加权方法、最小重加权有效比例。该比例只反映窗口重叠，未校正自相关。

[`src/entropy.jl · L122`](../src/entropy.jl#L122) · [English](functions_en.md#fn-entropy-122) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="fn-entropy-124"></a>

### `_entropy_increment → nw`

为指定切分确定窗口数，计算不同任务的随机数流偏移时也使用此值。

```text
nw(k)
```

| 参数 | 含义 |
| --- | --- |
| `k` | 前缀长度，正整数。 |

**返回值与副作用**<br>
返回外层提供的固定窗口数，或 `ceil(Int,sqrt(k))`。

[`src/entropy.jl · L124`](../src/entropy.jl#L124) · [English](functions_en.md#fn-entropy-124) · [↑ 本节](#wrapper) · [↑ 目录](#index)

<a id="swap"></a>

## 18 · 固定区域 SWAP 与比值法

[↑ 目录](#index) · [English](functions_en.md#swap) · `RydbergQMC.ReplicaSwap`

[`SwapSampler` · 字段](#fn-entropy-swap-11) · [`SwapSampler`](#fn-entropy-swap-28) · [`rot`](#fn-entropy-swap-42) · [`compatible`](#fn-entropy-swap-43) · [`translate!`](#fn-entropy-swap-57) · [`prepare!`](#fn-entropy-swap-73) · [`logadd`](#fn-entropy-swap-97) · [`logpair`](#fn-entropy-swap-101) · [`sigmoid`](#fn-entropy-swap-102) · [`bridge`](#fn-entropy-swap-108) · [`heatbath!`](#fn-entropy-swap-114) · [`swap_sweep!`](#fn-entropy-swap-131) · [`check_arms`](#fn-entropy-swap-167) · [`check_swap`](#fn-entropy-swap-183) · [`sector_means`](#fn-entropy-swap-188) · [`jk`](#fn-entropy-swap-200) · [`ratio_profile`](#fn-entropy-swap-210)

两份副本共用四条从接缝指向自由端点的投影臂，依次为 `L1,L2,R1,R2`。前 `l` 个格点跨副本连接，其余格点在原副本内连接。

<a id="fn-entropy-swap-11"></a>

### `ReplicaSwap.SwapSampler` · 字段

保存两个副本在测量面处的连接及四条投影臂。

```text
SwapSampler(
    arms::NTuple{4, A}, rng::R, n::Int, l::Int, periodic::Bool, shifts::NTuple{4, Int})
```

| 字段 | 含义 |
| --- | --- |
| `arms` | 按 `L₁,L₂,R₁,R₂` 排列的四个投影采样器，均从测量面指向自由端。 |
| `rng` | 四臂及连接更新共用的随机数发生器。 |
| `n` | 每个副本的格点数。 |
| `l` | 当前交换前缀的长度，范围为 `0:n`。 |
| `periodic` | 是否启用均匀环上的平移更新。 |
| `shifts` | 四臂各自的循环偏移量，顺序与 `arms` 一致，取值为 `0:n-1`。 |

**对象与用法**<br>
可变采样状态。前 `l` 个格点交叉连接，其余格点在原副本内直连。

[`src/entropy/swap.jl · L11`](../src/entropy/swap.jl#L11) · [English](functions_en.md#fn-entropy-swap-11) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-28"></a>

### `ReplicaSwap.SwapSampler`

为指定的 SWAP 区域构造双副本投影采样器。

```text
SwapSampler(
    model::SSEModel, K::Integer, l::Integer;
    rng=Random.default_rng(), periodic=false, initial=nothing)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 四臂共用的 `SSEModel`，要求 `Ω > 0`。 |
| `K` | 单臂的正偶数投影幂。每个副本包含 `2K` 个算符。 |
| `l` | 交换区域为 `1:l`，允许 `0 ≤ l ≤ model.L`。 |
| `rng` | 本条链的随机数发生器，默认使用 Julia 的当前任务生成器。 |
| `periodic` | 默认关闭。仅在相互作用具有严格循环平移对称性时启用。 |
| `initial` | 两条左臂的起始占据向量对，每个长 `model.L`。默认 `nothing` 随机生成两者。 |

**返回值与副作用**<br>
返回 `SwapSampler`。两条右臂按指定前缀配对，四个初始偏移量均为零。

[`src/entropy/swap.jl · L28`](../src/entropy/swap.jl#L28) · [English](functions_en.md#fn-entropy-swap-28) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-42"></a>

### `ReplicaSwap.rot`

把测量面的格点编号换算为平移后投影臂的局部编号。

```text
rot(i, k, n)
```

| 参数 | 含义 |
| --- | --- |
| `i` | 从 1 开始的测量面格点编号。 |
| `k` | 循环偏移量，范围为 `0:n-1`。 |
| `n` | 环上格点总数。 |

**返回值与副作用**<br>
返回 `mod1(i+k,n)`。实现至多减一次 `n`，调用方须保证输入范围。

[`src/entropy/swap.jl · L42`](../src/entropy/swap.jl#L42) · [English](functions_en.md#fn-entropy-swap-42) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-43"></a>

### `ReplicaSwap.compatible`

逐格点检查候选平移是否保留当前交换前缀的连接。

```text
compatible(s, shifts)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 提供四臂占据和当前长度 `l` 的 `SwapSampler`。 |
| `shifts` | 按臂顺序排列的四个候选偏移量，每个在 `0:s.n-1` 内。 |

**返回值与副作用**<br>
返回布尔值。合法时前缀内两对交叉占据相同，前缀外两对直连占据相同。不会修改状态。

[`src/entropy/swap.jl · L43`](../src/entropy/swap.jl#L43) · [English](functions_en.md#fn-entropy-swap-43) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-57"></a>

### `ReplicaSwap.translate!`

先尝试分别平移两个副本，再尝试整体平移四臂。

```text
translate!(s)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 具有循环平移对称性的 `SwapSampler`。函数直接使用 `s.rng` 和当前偏移量。 |

**返回值与副作用**<br>
仅在相应连接检查通过时更新 `s.shifts`。算符串保持原样，返回 `nothing`。

[`src/entropy/swap.jl · L57`](../src/entropy/swap.jl#L57) · [English](functions_en.md#fn-entropy-swap-57) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-73"></a>

### `ReplicaSwap.prepare!`

更新首个单格点算符之后的线段，为测量面首段的联合热浴更新准备权重。

```text
prepare!(arm, i)
```

| 参数 | 含义 |
| --- | --- |
| `arm` | 已完成对角更新、事件表有效的一条投影臂。 |
| `i` | 该臂上已计入平移的格点编号。 |

**返回值与副作用**<br>
原地更新内部线段。返回 `(i, hi, right, x, v0, v1)` 命名元组。首段占据为 `x`，事件表范围为 `1:hi`，右端算符位置 `right=0` 表示自由端。`v0,v1` 是相对当前占据的对数权重。

[`src/entropy/swap.jl · L73`](../src/entropy/swap.jl#L73) · [English](functions_en.md#fn-entropy-swap-73) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-97"></a>

### `ReplicaSwap.logadd`

稳定地计算两个非负权重之和的对数。

```text
logadd(a, b)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 第一个权重的自然对数，零权重用 `-Inf`。 |
| `b` | 第二个权重的自然对数，同样允许 `-Inf`。 |

**返回值与副作用**<br>
返回 `log(exp(a)+exp(b))`，两个权重都为零时返回 `-Inf`。

[`src/entropy/swap.jl · L97`](../src/entropy/swap.jl#L97) · [English](functions_en.md#fn-entropy-swap-97) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-101"></a>

### `ReplicaSwap.logpair`

对相连两臂允许的共同占据 0 和 1 求和。

```text
logpair(x, y)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 第一臂的首段记录，含 `v0,v1`。 |
| `y` | 待配对臂在同一物理格点上的首段记录。 |

**返回值与副作用**<br>
返回 `logadd(x.v0+y.v0, x.v1+y.v1)`，即该配对总权重的对数。

[`src/entropy/swap.jl · L101`](../src/entropy/swap.jl#L101) · [English](functions_en.md#fn-entropy-swap-101) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-102"></a>

### `ReplicaSwap.sigmoid`

将两个候选状态的对数权重差稳定地换算成热浴概率。

```text
sigmoid(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 目标状态的对数权重减另一状态的对数权重。 |

**返回值与副作用**<br>
返回 `1/(1+exp(-x))`。当 `x` 为负无穷或正无穷时分别得到 0 或 1。

[`src/entropy/swap.jl · L102`](../src/entropy/swap.jl#L102) · [English](functions_en.md#fn-entropy-swap-102) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-108"></a>

### `ReplicaSwap.bridge`

在直连与交叉连接先验相等时，计算切换到另一种连接的条件概率。

```text
bridge(x, y, z, w, swapped)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 副本 1 左臂的 `prepare!` 记录。 |
| `y` | 副本 2 左臂在同一格点的记录。 |
| `z` | 副本 1 右臂的记录。 |
| `w` | 副本 2 右臂的记录。 |
| `swapped` | 当前为交叉连接时传 `true`，直连时传 `false`。 |

**返回值与副作用**<br>
返回另一种连接的权重占两种连接总权重的比例，不改变实际连接。

[`src/entropy/swap.jl · L108`](../src/entropy/swap.jl#L108) · [English](functions_en.md#fn-entropy-swap-108) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-114"></a>

### `ReplicaSwap.heatbath!`

按热浴概率联合更新一对已连接首段的共同占据。

```text
heatbath!(rng, a, b, x, y)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 为这次热浴抽样提供随机数。 |
| `a` | 配对中的第一条投影臂。 |
| `b` | 与 `a` 相连的另一条投影臂。 |
| `x` | 第一臂由 `prepare!` 返回的首段记录。 |
| `y` | 第二臂的对应记录，须满足 `x.x == y.x`。 |

**返回值与副作用**<br>
若共同占据改变，则同步翻转两臂首段并维护端点和缓存。返回 `nothing`。

[`src/entropy/swap.jl · L114`](../src/entropy/swap.jl#L114) · [English](functions_en.md#fn-entropy-swap-114) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-131"></a>

### `ReplicaSwap.swap_sweep!`

在固定交换长度下执行四臂对角更新和逐格点热浴更新。

```text
swap_sweep!(s::SwapSampler, measure=true)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 待更新的 `SwapSampler`。均匀周期环启用平移时还会尝试移动测量面。 |
| `measure` | 可选位置参数，默认 `true`，测量增减一个格点的双向连接概率。 |

**返回值与副作用**<br>
原地推进采样器并返回 `(forward, backward)` 命名元组，对应 `l+1` 和 `l-1`。无邻接长度的方向返回 0，关闭测量时两项均为 0。

[`src/entropy/swap.jl · L131`](../src/entropy/swap.jl#L131) · [English](functions_en.md#fn-entropy-swap-131) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-167"></a>

### `ReplicaSwap.check_arms`

核查各臂的算符数、矩阵元以及键占据缓存。

```text
check_arms(arms)
```

| 参数 | 含义 |
| --- | --- |
| `arms` | 要逐一回放的投影臂集合，通常为四臂元组。 |

**返回值与副作用**<br>
全部通过时返回 `true`。若回放结果与缓存不符或组态非法则报错。

[`src/entropy/swap.jl · L167`](../src/entropy/swap.jl#L167) · [English](functions_en.md#fn-entropy-swap-167) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-183"></a>

### `ReplicaSwap.check_swap`

同时检查当前前缀连接与四臂的内部一致性。

```text
check_swap(s::SwapSampler)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 含当前偏移量与 SWAP 长度的采样器。 |

**返回值与副作用**<br>
成功时返回 `true`，连接或投影臂检查失败时抛出异常。

[`src/entropy/swap.jl · L183`](../src/entropy/swap.jl#L183) · [English](functions_en.md#fn-entropy-swap-183) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-188"></a>

### `ReplicaSwap.sector_means`

在一个固定交换长度的扇区运行一条链，统计双向连接概率。

```text
sector_means(s, warmup, keep)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 该扇区的 `SwapSampler`，运行后保留最终状态。 |
| `warmup` | 舍弃的热化轮数，取非负整数。 |
| `keep` | 参与平均的后续轮数，取正整数。 |

**返回值与副作用**<br>
结束时检查采样器，按顺序返回前向、后向概率均值组成的二元组。

[`src/entropy/swap.jl · L188`](../src/entropy/swap.jl#L188) · [English](functions_en.md#fn-entropy-swap-188) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-200"></a>

### `ReplicaSwap.jk`

从删一法的重复估计计算 jackknife 标准误。

```text
jk(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 每次删除一条独立链后重新计算得到的标量估计集合。 |

**返回值与副作用**<br>
返回标准误。少于两项时返回 `NaN`。

[`src/entropy/swap.jl · L200`](../src/entropy/swap.jl#L200) · [English](functions_en.md#fn-entropy-swap-200) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="fn-entropy-swap-210"></a>

### `ReplicaSwap.ratio_profile`

由相邻扇区的双向概率比累加得到前缀熵，同一扇区内的两项一起删链以保留协方差。

```text
ratio_profile(forward, backward)
```

| 参数 | 含义 |
| --- | --- |
| `forward` | 大小为 `(m+1) × runs` 的矩阵。第 `l+1` 行是长度 `l` 增加一个格点的各链均值，扇区间独立。 |
| `backward` | 同形矩阵，对应减去一个格点的均值。同一位置应来自相同轨迹，每个扇区至少两条链。 |

**返回值与副作用**<br>
返回长度 `0:m` 的 `(l, S2, stderr)` 命名元组数组。删链后若某个必要概率为零则报错。

[`src/entropy/swap.jl · L210`](../src/entropy/swap.jl#L210) · [English](functions_en.md#fn-entropy-swap-210) · [↑ 本节](#swap) · [↑ 目录](#index)

<a id="dynamic"></a>

## 19 · 动态 SWAP 区域

[↑ 目录](#index) · [English](functions_en.md#dynamic) · `RydbergQMC.DynamicSwap`

[`DynamicSampler` · 字段](#fn-entropy-dynamic-11) · [`DynamicSampler`](#fn-entropy-dynamic-21) · [`bits`](#fn-entropy-dynamic-30) · [`rotate`](#fn-entropy-dynamic-37) · [`interval`](#fn-entropy-dynamic-41) · [`current_interval`](#fn-entropy-dynamic-50) · [`enumerate!`](#fn-entropy-dynamic-67) · [`redraw!`](#fn-entropy-dynamic-101) · [`redraw_cut!` · DynamicSampler](#fn-entropy-dynamic-116) · [`OrbitSampler` · 字段](#fn-entropy-dynamic-130) · [`orbit_from_state`](#fn-entropy-dynamic-140) · [`OrbitSampler`](#fn-entropy-dynamic-146) · [`bucket`](#fn-entropy-dynamic-149) · [`orbit_counts!`](#fn-entropy-dynamic-151) · [`redraw_orbit!`](#fn-entropy-dynamic-211) · [`redraw_cut!` · OrbitSampler](#fn-entropy-dynamic-233) · [`sample!`](#fn-entropy-dynamic-241) · [`profile`](#fn-entropy-dynamic-265)

前缀长度 `l` 在 `0:m` 内变化，允许的长度由接缝处的占据决定。`DynamicSampler` 使用基本更新，`OrbitSampler` 还枚举臂排列和允许的平移。

<a id="fn-entropy-dynamic-11"></a>

### `DynamicSwap.DynamicSampler` · 字段

保存基础动态 SWAP 的状态和重抽前缀长度用的工作区。

```text
DynamicSampler(
    swap::S, m::Int, choices::Vector{NTuple{4, Int}},
    rotations::Vector{NTuple{4, UInt64}}, counts::Vector{Int})
```

| 字段 | 含义 |
| --- | --- |
| `swap` | 含当前前缀长度和四条投影臂的 `SwapSampler`。 |
| `m` | 允许的最大前缀长度。 |
| `choices` | 候选元组 `(u,v,lo,hi)` 的缓存，记录两个副本的偏移量和合法长度区间。 |
| `rotations` | 按偏移量缓存两条左臂的位串和各副本左右臂的异或掩码。 |
| `counts` | 长度为 `m+2` 的差分数组。前 `l+1` 项的和是长度 `l` 的合法组合数。 |

**对象与用法**<br>
结构体持有可变缓冲区。每次重抽长度时会复用这些数组。

[`src/entropy/dynamic.jl · L11`](../src/entropy/dynamic.jl#L11) · [English](functions_en.md#fn-entropy-dynamic-11) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-21"></a>

### `DynamicSwap.DynamicSampler`

建立基础动态采样器，给每个前缀长度相同的先验权重。

```text
DynamicSampler(
    model::SSEModel, K::Integer, m::Integer;
    rng=Random.default_rng(), periodic=false, initial=nothing, l=0)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 投影使用的 `SSEModel`，要求 `Ω > 0`。 |
| `K` | 每条投影臂上的算符数，须为正偶数。 |
| `m` | 最大交换长度，满足 `0 ≤ m ≤ model.L`。 |
| `rng` | 投影臂和长度抽样共用的发生器，默认使用 Julia 的当前任务生成器。 |
| `periodic` | 默认关闭。仅均匀周期环可用，开启时同一副本的两臂共用偏移量。 |
| `initial` | 两条左臂各自的起始占据向量，每个长 `model.L`。默认 `nothing` 随机生成。 |
| `l` | 起始交换长度，范围为 `0:m`，默认 0。 |

**返回值与副作用**<br>
返回 `DynamicSampler`。开链或超过 64 个格点时，重抽长度这一步固定当前偏移量。

[`src/entropy/dynamic.jl · L21`](../src/entropy/dynamic.jl#L21) · [English](functions_en.md#fn-entropy-dynamic-21) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-30"></a>

### `DynamicSwap.bits`

将一条臂在测量面上的二进制占据打包为机器字。

```text
bits(a)
```

| 参数 | 含义 |
| --- | --- |
| `a` | 从 1 编号的二进制占据向量，长度不超过 64。 |

**返回值与副作用**<br>
返回 `UInt64`。格点 1 对应最低位，格点 `i` 对应位 `i-1`。

[`src/entropy/dynamic.jl · L30`](../src/entropy/dynamic.jl#L30) · [English](functions_en.md#fn-entropy-dynamic-30) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-37"></a>

### `DynamicSwap.rotate`

在格点对应的有效位内向右循环移动一位。

```text
rotate(x, n)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 占据位串，高于低 `n` 位的部分必须为零。 |
| `n` | 格点总数，范围为 1 到 64。 |

**返回值与副作用**<br>
返回旋转后的位串，原最低位移到第 `n-1` 位。

[`src/entropy/dynamic.jl · L37`](../src/entropy/dynamic.jl#L37) · [English](functions_en.md#fn-entropy-dynamic-37) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-41"></a>

### `DynamicSwap.interval`

给定两副本的偏移量后，求所有满足测量面连接条件的交换长度。

```text
interval(x, y, z1, z2, m)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 副本 1 左臂平移后的 `UInt64` 占据。 |
| `y` | 副本 2 左臂平移后的占据。 |
| `z1` | 副本 1 左、右臂平移后占据的异或掩码。 |
| `z2` | 副本 2 对应的左右臂异或掩码。 |
| `m` | 允许的最大前缀长度，范围为 `0:n`。 |

**返回值与副作用**<br>
返回闭区间 `(lo,hi)`。必须交换的最末格点给出下限，必须直连的首个格点限制上限。`lo > hi` 表示无解。

[`src/entropy/dynamic.jl · L41`](../src/entropy/dynamic.jl#L41) · [English](functions_en.md#fn-entropy-dynamic-41) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-50"></a>

### `DynamicSwap.current_interval`

保持偏移量不变，直接扫描格点以确定可移动的前缀边界。

```text
current_interval(s, m)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 已满足当前连接的 `SwapSampler`，同一副本的两臂共用偏移。 |
| `m` | 扫描至第 `m` 个格点，满足 `s.l ≤ m ≤ s.n`。 |

**返回值与副作用**<br>
返回包含当前长度的合法闭区间 `(lo,hi)`，不依赖 64 位掩码。

[`src/entropy/dynamic.jl · L50`](../src/entropy/dynamic.jl#L50) · [English](functions_en.md#fn-entropy-dynamic-50) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-67"></a>

### `DynamicSwap.enumerate!`

枚举平移与前缀长度的合法组合，并按长度统计重数。

```text
enumerate!(d::DynamicSampler)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 基础 `DynamicSampler`，提供当前测量面及可复用的枚举缓存。 |

**返回值与副作用**<br>
更新候选记录和长度差分数组。返回 `(nc,total)`，分别为有效区间数和这些区间包含的长度数之和。

[`src/entropy/dynamic.jl · L67`](../src/entropy/dynamic.jl#L67) · [English](functions_en.md#fn-entropy-dynamic-67) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-101"></a>

### `DynamicSwap.redraw!`

从已枚举的合法组合中等概率抽取一组双副本偏移量和长度。

```text
redraw!(d::DynamicSampler, nc, total)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 刚执行过 `enumerate!` 的基础采样器。 |
| `nc` | 候选缓存中有效的前 `nc` 条区间记录。 |
| `total` | 同一次枚举返回的合法组合总数，用作抽样上限。 |

**返回值与副作用**<br>
更新 `d.swap.shifts` 和 `d.swap.l`，返回 `nothing`。

[`src/entropy/dynamic.jl · L101`](../src/entropy/dynamic.jl#L101) · [English](functions_en.md#fn-entropy-dynamic-101) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-116"></a>

### `DynamicSwap.redraw_cut!` · DynamicSampler

在基础动态法中先枚举合法区间，再联合抽取长度和成对偏移量。

```text
redraw_cut!(d::DynamicSampler)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 使用同副本成对偏移的 `DynamicSampler`。 |

**返回值与副作用**<br>
更新长度、偏移量和缓存。返回用于归一化长度计数的合法组合总数。

[`src/entropy/dynamic.jl · L116`](../src/entropy/dynamic.jl#L116) · [English](functions_en.md#fn-entropy-dynamic-116) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-130"></a>

### `DynamicSwap.OrbitSampler` · 字段

保存增强动态 SWAP 的采样状态和四臂平移、排列匹配的工作区。

```text
OrbitSampler(
    swap::S, m::Int, counts::Vector{Int}, rot::Matrix{UInt64}, periods::Vector{Int},
    heads::Vector{Int}, links::Vector{NTuple{3, Int}}, choices::Vector{NTuple{7, Int}})
```

| 字段 | 含义 |
| --- | --- |
| `swap` | 包含当前连接和四臂状态的 `SwapSampler`。 |
| `m` | 允许的最大前缀长度。 |
| `counts` | 按长度统计合法组合的差分数组，长度为 `m+2`。 |
| `rot` | 大小为 `4 × n` 的位串表，每行缓存一条臂的不同平移。 |
| `periods` | 每臂的不同平移数，开链均为 1。 |
| `heads` | 异或掩码哈希表的桶首索引，0 表示空桶。 |
| `links` | 记录第 2、4 臂的平移索引和同桶下一条记录的位置。 |
| `choices` | 每条记录包含累计组合数、长度上限、排列编号和四个平移索引。 |

**对象与用法**<br>
内部状态对象。在每次联合抽样时复用缓存。

[`src/entropy/dynamic.jl · L130`](../src/entropy/dynamic.jl#L130) · [English](functions_en.md#fn-entropy-dynamic-130) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-140"></a>

### `DynamicSwap.orbit_from_state`

用基础采样器的当前状态建立增强采样器的工作区。

```text
orbit_from_state(s::DynamicSampler)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 格点数不超过 64 的基础 `DynamicSampler`。 |

**返回值与副作用**<br>
返回共享原 `swap` 和 `counts` 的 `OrbitSampler`。转换后应只用增强版继续更新，避免基础版读取不再成对的偏移量。

[`src/entropy/dynamic.jl · L140`](../src/entropy/dynamic.jl#L140) · [English](functions_en.md#fn-entropy-dynamic-140) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-146"></a>

### `DynamicSwap.OrbitSampler`

直接从模型建立增强动态采样器，允许对四条臂重新配对。

```text
OrbitSampler(model, K, m;kwargs...)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 投影使用的 `SSEModel`，要求 `Ω > 0` 且格点数不超过 64。 |
| `K` | 单臂的正偶数投影幂。 |
| `m` | 最大交换前缀长度，范围为 `0:model.L`。 |
| `kwargs` | 转交给 `DynamicSampler` 的随机数发生器 `rng`、均匀环平移开关 `periodic=false`、起始占据向量对 `initial=nothing` 和起始长度 `l=0`。 |
| `rng` | 投影臂和长度抽样共用的发生器，默认使用 Julia 的当前任务生成器。 |
| `periodic` | 默认关闭。仅均匀周期环可用，开启时同一副本的两臂共用偏移量。 |
| `initial` | 两条左臂各自的起始占据向量，每个长 `model.L`。默认 `nothing` 随机生成。 |
| `l` | 起始交换长度，范围为 `0:m`，默认 0。 |

**返回值与副作用**<br>
返回 `OrbitSampler`。开链也会采样臂的排列，只有平移对称的周期环允许独立平移。

[`src/entropy/dynamic.jl · L146`](../src/entropy/dynamic.jl#L146) · [English](functions_en.md#fn-entropy-dynamic-146) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-149"></a>

### `DynamicSwap.bucket`

将一对臂的异或掩码映射到匹配表的桶。

```text
bucket(key, mask)
```

| 参数 | 含义 |
| --- | --- |
| `key` | 两条平移后位串的 `UInt64` 异或值。 |
| `mask` | 桶数减一。桶数必须是 2 的幂。 |

**返回值与副作用**<br>
返回从 1 开始的桶编号。命中同一桶的候选仍需比较完整掩码。

[`src/entropy/dynamic.jl · L149`](../src/entropy/dynamic.jl#L149) · [English](functions_en.md#fn-entropy-dynamic-149) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-151"></a>

### `DynamicSwap.orbit_counts!`

按逐格点偶校验匹配四臂平移。固定第 1 臂后，对其余三臂的六种排列逐一求合法长度区间。

```text
orbit_counts!(d::OrbitSampler)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 已准备好四个测量面占据向量的 `OrbitSampler`。 |

**返回值与副作用**<br>
重建平移、哈希匹配、候选记录和差分计数。返回去除重复位串平移后的合法组合总数，无合法组合时报错。

[`src/entropy/dynamic.jl · L151`](../src/entropy/dynamic.jl#L151) · [English](functions_en.md#fn-entropy-dynamic-151) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-211"></a>

### `DynamicSwap.redraw_orbit!`

联合抽取前缀长度、四臂排列和独立平移，在等价平移中均匀恢复实际偏移量。

```text
redraw_orbit!(d, total)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 刚执行过 `orbit_counts!` 的增强采样器。 |
| `total` | 该次计数得到的合法组合总数。 |

**返回值与副作用**<br>
原地更新 `d.swap.l`、`d.swap.arms` 和 `d.swap.shifts`，返回 `nothing`。

[`src/entropy/dynamic.jl · L211`](../src/entropy/dynamic.jl#L211) · [English](functions_en.md#fn-entropy-dynamic-211) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-233"></a>

### `DynamicSwap.redraw_cut!` · OrbitSampler

在增强动态法中重新统计合法排列与平移并抽取新的切分。

```text
redraw_cut!(d::OrbitSampler)
```

| 参数 | 含义 |
| --- | --- |
| `d` | 允许独立平移和重新配对的 `OrbitSampler`，开链只重新配对。 |

**返回值与副作用**<br>
更新四臂顺序、偏移量、长度和缓存。返回归一化长度计数所需的组合总数。

[`src/entropy/dynamic.jl · L233`](../src/entropy/dynamic.jl#L233) · [English](functions_en.md#fn-entropy-dynamic-233) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-241"></a>

### `DynamicSwap.sample!`

交替执行固定长度扫描和切分热浴抽样。每轮把所有长度的条件概率累加到直方图。

```text
sample!(histogram, d, warmup, keep)
```

| 参数 | 含义 |
| --- | --- |
| `histogram` | 长度为 `d.m+1` 的浮点向量，位置 `l+1` 对应长度 `l`。新链应传入零向量。 |
| `d` | 基础 `DynamicSampler` 或增强 `OrbitSampler`。 |
| `warmup` | 舍弃的热化轮数，取非负整数。 |
| `keep` | 累积条件概率的测量轮数，取正整数。 |

**返回值与副作用**<br>
更新采样器，直方图总量增加 `keep`。返回 `(trips,moves)`，分别是测量期内 `0 → m → 0` 的完整往返次数和长度改变的轮数。

[`src/entropy/dynamic.jl · L241`](../src/entropy/dynamic.jl#L241) · [English](functions_en.md#fn-entropy-dynamic-241) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="fn-entropy-dynamic-265"></a>

### `DynamicSwap.profile`

用空区与各长度的概率比计算整条熵曲线，按整条链执行 jackknife。

```text
profile(histogram)
```

| 参数 | 含义 |
| --- | --- |
| `histogram` | 大小为 `(m+1) × runs` 的累计概率矩阵。行 `l+1` 表示长度 `l`，每列对应一条等长独立链，至少两列。 |

**返回值与副作用**<br>
返回 `0:m` 各切分的 `(l,S2,stderr)` 命名元组数组，其中 `S2=log(P(0)/P(l))`。若任一次删链后有长度的总权重为零则报错。

[`src/entropy/dynamic.jl · L265`](../src/entropy/dynamic.jl#L265) · [English](functions_en.md#fn-entropy-dynamic-265) · [↑ 本节](#dynamic) · [↑ 目录](#index)

<a id="endpoint"></a>

## 20 · 投影端点与四链收缩

[↑ 目录](#index) · [English](functions_en.md#endpoint) · `RydbergQMC.Endpoint`

[`packstate`](#fn-entropy-endpoint-10) · [`EndpointEnsemble` · 字段](#fn-entropy-endpoint-28) · [`shift_rng`](#fn-entropy-endpoint-37) · [`record!`](#fn-entropy-endpoint-38) · [`normalize_histograms`](#fn-entropy-endpoint-51) · [`ensemble` · 已有样本](#fn-entropy-endpoint-70) · [`ensemble` · 从模型采样](#fn-entropy-endpoint-87) · [`ensemble → run!`](#fn-entropy-endpoint-93) · [`labels`](#fn-entropy-endpoint-120) · [`addproduct!`](#fn-entropy-endpoint-131) · [`contractions`](#fn-entropy-endpoint-151) · [`ratio_stats`](#fn-entropy-endpoint-189) · [`renyi2`](#fn-entropy-endpoint-216)

每条独立链使用一个 [`Histogram`](../src/entropy/endpoint.jl#L26)，即 `Dict{UInt64,Int}`。保留链标签才能做四条互异链的收缩和删链误差估计。

<a id="fn-entropy-endpoint-10"></a>

### `Endpoint.packstate`

校验并压缩一个自由端点的占据构型。

```text
packstate(x, n)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 非负整数掩码（排除 `Bool`），或长度为 `n`、元素为 0 或 1 的向量或元组。 |
| `n` | 格点总数，范围为 1 到 64。 |

**返回值与副作用**<br>
返回 `UInt64`。最低位对应格点 1。超出有效位数的掩码、错误长度或非二进制数据会触发异常。

[`src/entropy/endpoint.jl · L10`](../src/entropy/endpoint.jl#L10) · [English](functions_en.md#fn-entropy-endpoint-10) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-28"></a>

### `Endpoint.EndpointEnsemble` · 字段

保存独立链的端点频率。等权试探态下，这些频率估计的是归一化到总和为 1 的非负波函数振幅。

```text
EndpointEnsemble(
    N::Int, masks::Vector{UInt64}, frequencies::Matrix{Float64}, reflect::Bool)
```

| 字段 | 含义 |
| --- | --- |
| `N` | 系统格点总数。 |
| `masks` | 所有链观察到的不同位串，每行对应一个 `UInt64`。 |
| `frequencies` | 行对应 `masks`，列对应独立链。每列和为 1。 |
| `reflect` | 记录构造直方图时是否已计入镜像。 |

**对象与用法**<br>
构造 `EndpointEnsemble`。建议通过 `ensemble` 从数据生成，直接构造时调用方需保证各字段一致。

[`src/entropy/endpoint.jl · L28`](../src/entropy/endpoint.jl#L28) · [English](functions_en.md#fn-entropy-endpoint-28) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-37"></a>

### `Endpoint.shift_rng`

为随机循环平移单独建立随机数流，保持投影链的随机数序列不变。

```text
shift_rng(periodic, seed, r)
```

| 参数 | 含义 |
| --- | --- |
| `periodic` | 只有允许周期平移时才设为 `true`。 |
| `seed` | 所有链共用的基础种子。 |
| `r` | 从 1 开始的独立链编号。 |

**返回值与副作用**<br>
启用时返回 `Xoshiro(1_000_000_000 + seed + r)`，否则返回 `nothing`。

[`src/entropy/endpoint.jl · L37`](../src/entropy/endpoint.jl#L37) · [English](functions_en.md#fn-entropy-endpoint-37) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-38"></a>

### `Endpoint.record!`

将一个端点及可选的镜像计入当前链的直方图。

```text
record!(h, x::UInt64, n, rng, reflect)
```

| 参数 | 含义 |
| --- | --- |
| `h` | 将 `UInt64` 位串映射到整数次数的可变字典。 |
| `x` | 已压缩的端点位串。 |
| `n` | 位串的有效格点数。 |
| `rng` | 平移随机数发生器。传入 `nothing` 可保持原位置。 |
| `reflect` | 若为 `true`，再记录一次平移后构型的格点反序。 |

**返回值与副作用**<br>
原地增加 `h` 中的计数并返回 `nothing`。开启反射时，每个样本贡献两次计数，即使两者相同。

[`src/entropy/endpoint.jl · L38`](../src/entropy/endpoint.jl#L38) · [English](functions_en.md#fn-entropy-endpoint-38) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-51"></a>

### `Endpoint.normalize_histograms`

合并各链的位串索引，再按链分别归一化计数。

```text
normalize_histograms(hist, n, reflect)
```

| 参数 | 含义 |
| --- | --- |
| `hist` | 至少四个非空的端点计数字典，每条独立链一个。 |
| `n` | 系统格点数。 |
| `reflect` | 直方图中是否已计入反射样本。此处仅记录该标志。 |

**返回值与副作用**<br>
返回 `EndpointEnsemble`。某链未出现的位串在对应列中的频率为零。

[`src/entropy/endpoint.jl · L51`](../src/entropy/endpoint.jl#L51) · [English](functions_en.md#fn-entropy-endpoint-51) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-70"></a>

### `Endpoint.ensemble` · 已有样本

直接从已保存的自由投影端点构建系综。

```text
ensemble(chains, n::Integer; periodic=false, reflect=false, seed=0)
```

| 参数 | 含义 |
| --- | --- |
| `chains` | 至少四条独立、非空、模型与投影幂一致的链。每条链包含整数掩码或二进制占据向量或元组。同一算符串的两端归入同一链。 |
| `n` | 每个端点的格点数，范围为 1 到 64。 |
| `periodic` | 是否对每个端点作随机循环平移，默认关闭。需自行确认平移对称性。 |
| `reflect` | 是否计入反射构型，默认关闭。需自行确认反射对称性。 |
| `seed` | 平移所用的基础随机种子，默认 0。 |

**返回值与副作用**<br>
返回按链归一化的 `EndpointEnsemble`，无需运行新的蒙卡轨迹。

[`src/entropy/endpoint.jl · L70`](../src/entropy/endpoint.jl#L70) · [English](functions_en.md#fn-entropy-endpoint-70) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-87"></a>

### `Endpoint.ensemble` · 从模型采样

从模型启动独立投影链，在线累计两个自由端点的频率。

```text
ensemble(
    model::SSEModel, K::Integer;
    runs, warmup, keep, seed, periodic=false, reflect=false, threaded=true)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 至多 64 个格点且 `Ω > 0` 的 `SSEModel`。 |
| `K` | 单条自由投影串的算符总数，取正偶数。 |
| `runs` | 独立链数，至少 4 条。估计删链标准误需要至少 5 条。 |
| `warmup` | 每条链丢弃的预热轮数，非负。 |
| `keep` | 每条链用于统计的轮数，取正整数。 |
| `seed` | 基础种子。第 `r` 条投影链使用 `seed+r`。 |
| `periodic` | 均匀周期环可开启随机平移，默认关闭。 |
| `reflect` | 反射对称模型可计入镜像，默认关闭。 |
| `threaded` | 默认 `true`，有多条 Julia 线程时并行运行各链。 |

**返回值与副作用**<br>
返回 `EndpointEnsemble`。每链采集 `2keep` 个相关端点，反射平均不会增加独立链数。

[`src/entropy/endpoint.jl · L87`](../src/entropy/endpoint.jl#L87) · [English](functions_en.md#fn-entropy-endpoint-87) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-93"></a>

### `ensemble → run!`

模型版 `ensemble` 的局部函数。完成一条链的初始化、预热和双端采样。

```text
run!(r)
```

| 参数 | 含义 |
| --- | --- |
| `r` | 独立链编号。按编号循环选择随机、全空、偶格点占据和奇格点占据初态。 |

**返回值与副作用**<br>
只更新当前链的 `hist[r]`，返回 `nothing`。

[`src/entropy/endpoint.jl · L93`](../src/entropy/endpoint.jl#L93) · [English](functions_en.md#fn-entropy-endpoint-93) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-120"></a>

### `Endpoint.labels`

按子系统占据模式分组，为实际出现的模式连续编号。

```text
labels(masks, subset)
```

| 参数 | 含义 |
| --- | --- |
| `masks` | 全系统位串序列。 |
| `subset` | 所选格点对应位为 1 的位掩码，可选择不连续格点。 |

**返回值与副作用**<br>
返回 `(ids, count)`。每个输入有一个从 1 开始的标签，`count` 为不同模式数。

[`src/entropy/endpoint.jl · L120`](../src/entropy/endpoint.jl#L120) · [English](functions_en.md#fn-entropy-endpoint-120) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-131"></a>

### `Endpoint.addproduct!`

将 `scale × UᵀVᵀ` 的指定行中属于下三角的部分，累加到压缩存储的缓冲区。

```text
addproduct!(dst, U, V, lo, hi, scale)
```

| 参数 | 含义 |
| --- | --- |
| `dst` | 可写向量，按行存放第 `lo` 到 `hi` 行的下三角元素，至少容纳这些行号之和个元素。 |
| `U` | 按列存储的稀疏矩阵，形状为 `nb × na`，表示第一条链的振幅矩阵转置。 |
| `V` | 形状为 `na × nb` 的第二个稀疏振幅矩阵，列内行号升序。 |
| `lo` | 要累加的首行，按 1 编号。 |
| `hi` | 要累加的末行，含该行，且不超过 `na`。 |
| `scale` | 乘积系数，对称化交叉项通常使用 0.5。 |

**返回值与副作用**<br>
原地累加到 `dst`，返回 `nothing`。调用方负责初始化缓冲区。

[`src/entropy/endpoint.jl · L131`](../src/entropy/endpoint.jl#L131) · [English](functions_en.md#fn-entropy-endpoint-131) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-151"></a>

### `Endpoint.contractions`

分块计算各链对的对称化约化矩阵之间的 Frobenius 内积。

```text
contractions(e, subset, pairs)
```

| 参数 | 含义 |
| --- | --- |
| `e` | 包含逐链振幅频率的 `EndpointEnsemble`。 |
| `subset` | 子系统的位掩码。实现选择观测到的不同模式数较少的一侧做收缩。 |
| `pairs` | 无序链对 `(i,j)` 的列表，编号从 1 开始。 |

**返回值与副作用**<br>
返回 `(G, plugin)`。Gram 矩阵 `G` 的阶数为 `length(pairs)+1`，最后一个索引对应平均振幅。`plugin` 是直接代入平均振幅得到的熵诊断值。

[`src/entropy/endpoint.jl · L151`](../src/entropy/endpoint.jl#L151) · [English](functions_en.md#fn-entropy-endpoint-151) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-189"></a>

### `Endpoint.ratio_stats`

将四链收缩比转换为纯度、熵和整链 jackknife 误差。

```text
ratio_stats(num, den, nsmall, plugin)
```

| 参数 | 含义 |
| --- | --- |
| `num` | 分子和向量。首项包含所有组合，第 `r+1` 项去掉第 `r` 条链。 |
| `den` | 与 `num` 同序、同长度的归一化分母和。 |
| `nsmall` | 二分后较小一侧的格点数，决定熵上界 `nsmall*log(2)`。 |
| `plugin` | 用平均频率直接计算的熵，原样保留作对照。 |

**返回值与副作用**<br>
返回 `S2`、`stderr`、`purity`、`plugin`、`jackknife_corrected` 和 `status`。少于 5 条链或任一所需收缩和非正时，误差及偏差修正值为 `NaN`。

[`src/entropy/endpoint.jl · L189`](../src/entropy/endpoint.jl#L189) · [English](functions_en.md#fn-entropy-endpoint-189) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="fn-entropy-endpoint-216"></a>

### `Endpoint.renyi2`

对每组四条互异链的三种配对求和，估计给定子系统的二阶 Rényi 熵。

```text
renyi2(e::EndpointEnsemble, sites)
```

| 参数 | 含义 |
| --- | --- |
| `e` | 已归一化的 `EndpointEnsemble`。 |
| `sites` | 无重复的整数格点编号，取自 `1:e.N`，排除 `Bool`。 |

**返回值与副作用**<br>
返回与 `ratio_stats` 相同的命名元组。空集或全集的熵及标准误为 0、纯度为 1。其余结果保留采样波动，不裁剪。

[`src/entropy/endpoint.jl · L216`](../src/entropy/endpoint.jl#L216) · [English](functions_en.md#fn-entropy-endpoint-216) · [↑ 本节](#endpoint) · [↑ 目录](#index)

<a id="equilibrium"></a>

## 21 · 平衡增量与重加权

[↑ 目录](#index) · [English](functions_en.md#equilibrium) · `RydbergQMC.EquilibriumIncrement`

[`window_grid`](#fn-entropy-equilibrium-8) · [`window_grid → grid`](#fn-entropy-equilibrium-10) · [`prefix`](#fn-entropy-equilibrium-14) · [`bit`](#fn-entropy-equilibrium-15) · [`IncrementSampler` · 字段](#fn-entropy-equilibrium-17) · [`IncrementSampler`](#fn-entropy-equilibrium-37) · [`check_increment`](#fn-entropy-equilibrium-62) · [`pair!`](#fn-entropy-equilibrium-76) · [`update_arms!`](#fn-entropy-equilibrium-83) · [`rotations!`](#fn-entropy-equilibrium-113) · [`resample_mask!`](#fn-entropy-equilibrium-132) · [`sample!`](#fn-entropy-equilibrium-174) · [`contribution`](#fn-entropy-equilibrium-191) · [`contribution → weight`](#fn-entropy-equilibrium-196) · [`contribution → f`](#fn-entropy-equilibrium-201) · [`contribution → ess`](#fn-entropy-equilibrium-205) · [`increment`](#fn-entropy-equilibrium-217) · [`weighted_histogram`](#fn-entropy-equilibrium-227) · [`wham`](#fn-entropy-equilibrium-260)

`l` 是目标子系统大小，`k` 是其中实际交换的格点数。这里 `M` 表示 λ 窗口数。直方图的三个维度依次对应 `k+1`、独立链和窗口。

<a id="fn-entropy-equilibrium-8"></a>

### `EquilibriumIncrement.window_grid`

在反正弦平方根坐标上等分区间，为平衡增量法设置内部采样点和两侧重加权边界。

```text
window_grid(l::Integer, M::Integer=ceil(Int, sqrt(l)))
```

| 参数 | 含义 |
| --- | --- |
| `l` | 目标前缀的格点数，取正整数。 |
| `M` | 独立窗口数，取正整数。默认将 `sqrt(l)` 向上取整。 |

**返回值与副作用**<br>
返回 `M` 个按顺序排列的命名元组。每项含左边界 `left`、内部采样点 `lambda` 和右边界 `right`，整体覆盖 0 到 1。

[`src/entropy/equilibrium.jl · L8`](../src/entropy/equilibrium.jl#L8) · [English](functions_en.md#fn-entropy-equilibrium-8) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-10"></a>

### `window_grid → grid`

供 `window_grid` 使用的局部坐标变换。

```text
grid(t)
```

| 参数 | 含义 |
| --- | --- |
| `t` | 从 0 到窗口数 `M` 的坐标。整数为边界，半整数为采样点。 |

**返回值与副作用**<br>
返回 `sinpi(t/(2M))^2`，即对应的 λ 值。

[`src/entropy/equilibrium.jl · L10`](../src/entropy/equilibrium.jl#L10) · [English](functions_en.md#fn-entropy-equilibrium-10) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-14"></a>

### `EquilibriumIncrement.prefix`

构造前缀区域的位掩码。

```text
prefix(l)
```

| 参数 | 含义 |
| --- | --- |
| `l` | 前缀长度，取 0 到 64。 |

**返回值与副作用**<br>
返回低 `l` 位为 1 的 `UInt64`。长度为 0 时得到空掩码。

[`src/entropy/equilibrium.jl · L14`](../src/entropy/equilibrium.jl#L14) · [English](functions_en.md#fn-entropy-equilibrium-14) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-15"></a>

### `EquilibriumIncrement.bit`

取得单个格点对应的位掩码。

```text
bit(i)
```

| 参数 | 含义 |
| --- | --- |
| `i` | 从 1 开始的格点编号，最大为 64。 |

**返回值与副作用**<br>
返回 `UInt64(1) << (i-1)`。

[`src/entropy/equilibrium.jl · L15`](../src/entropy/equilibrium.jl#L15) · [English](functions_en.md#fn-entropy-equilibrium-15) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-17"></a>

### `EquilibriumIncrement.IncrementSampler` · 字段

保存一个平衡窗口的采样状态和预计算表。用 `u`、`v` 表示必须交换和必须直连的格点数，表索引为 `1+u+(l+1)*v`。

```text
IncrementSampler(
    base::S, l::Int, lambda::Float64, mask::UInt64, rot::Matrix{UInt64},
    prior::Vector{Float64}, conditional::Matrix{Float64}, orbit::Vector{NTuple{3, Int}},
    mass::Vector{Float64}, weights::Vector{Float64})
```

| 字段 | 含义 |
| --- | --- |
| `base` | 保存四条投影臂、平移量和随机数发生器的 `SwapSampler`。 |
| `l` | 目标区域由前 `l` 个格点组成。 |
| `lambda` | 当前窗口的内部采样参数，严格位于 0 与 1 之间。 |
| `mask` | 当前交换子集的 `UInt64` 掩码。置位的格点采用交叉配对。 |
| `rot` | 每臂在各允许平移下的端点掩码。周期链为 `4 × N`，开链为 `4 × 1`。 |
| `prior` | 每个类别的未归一化平移权重 `λ^u (1−λ)^v`。 |
| `conditional` | 每列是一个类别下的交换数条件分布。第 `k+1` 行对应交换 `k` 个格点。 |
| `orbit` | 相容候选的三元组缓冲区，记录两个副本的平移列号及类别索引。 |
| `mass` | 按候选顺序排列的累积抽样权重。 |
| `weights` | 本轮在每个类别中对相容平移求和的权重。 |

**对象与用法**<br>
构造可变采样器。通常用模型版构造函数生成相互一致的表和缓冲区。

[`src/entropy/equilibrium.jl · L17`](../src/entropy/equilibrium.jl#L17) · [English](functions_en.md#fn-entropy-equilibrium-17) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-37"></a>

### `EquilibriumIncrement.IncrementSampler`

初始化四条投影臂，并预计算在给定 λ 下自由格点的二项分布。

```text
IncrementSampler(
    model, K, l::Integer, lambda::Real;
    periodic=false, rng=Random.default_rng(), initial=nothing)
```

| 参数 | 含义 |
| --- | --- |
| `model` | 零温投影使用的 `SSEModel`，要求 `Ω>0`，格点数不超过 64。 |
| `K` | 每条投影臂的算符数，取正偶数。 |
| `l` | 目标前缀长度，满足 `1 ≤ l ≤ model.L`。 |
| `lambda` | 内部窗口参数，满足 `0 < lambda < 1`。距端点过近导致权重下溢时会报错。 |
| `periodic` | 是否枚举均匀环上的平移，默认关闭。 |
| `rng` | 本链随机数发生器，默认 `Random.default_rng()`。 |
| `initial` | 两个副本的占据向量对，每个向量长度为 `model.L`。默认 `nothing`，随机初始化。 |

**返回值与副作用**<br>
返回 `IncrementSampler`。当 `lambda ≥ 0.5` 时初始交换整个目标区域，否则从空集开始。

[`src/entropy/equilibrium.jl · L37`](../src/entropy/equilibrium.jl#L37) · [English](functions_en.md#fn-entropy-equilibrium-37) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-62"></a>

### `EquilibriumIncrement.check_increment`

检查交换区域、四臂的算符及缓存、平移后测量面的配对关系。

```text
check_increment(s::IncrementSampler)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 要校验的 `IncrementSampler`。 |

**返回值与副作用**<br>
一致时返回 `true`。掩码越界、缓存有误或连接不相容时抛出异常。

[`src/entropy/equilibrium.jl · L62`](../src/entropy/equilibrium.jl#L62) · [English](functions_en.md#fn-entropy-equilibrium-62) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-76"></a>

### `EquilibriumIncrement.pair!`

给新配对的两条首段抽取共同占据。旧占据可能不同，因此分别判断是否需要翻转。

```text
pair!(rng, a, b, x, y)
```

| 参数 | 含义 |
| --- | --- |
| `rng` | 抽取共同占据的随机数发生器。 |
| `a` | 新配对中的第一条投影臂。 |
| `b` | 新配对中的第二条投影臂。 |
| `x` | `ReplicaSwap.prepare!` 为 `a` 返回的首段信息，含当前占据和两种候选对数权重。 |
| `y` | `b` 的对应首段信息。 |

**返回值与副作用**<br>
按需修改两臂的首段和关联缓存，返回 `nothing`。

[`src/entropy/equilibrium.jl · L76`](../src/entropy/equilibrium.jl#L76) · [English](functions_en.md#fn-entropy-equilibrium-76) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-83"></a>

### `EquilibriumIncrement.update_arms!`

先更新四臂的对角算符，再逐格点更新内部线段、测量面配对和占据。目标区域内按 λ 和两种配对的条件权重抽样。

```text
update_arms!(s)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 保存当前平移、掩码和投影臂的窗口采样器。 |

**返回值与副作用**<br>
原地更新投影臂和 `s.mask`，返回 `nothing`。

[`src/entropy/equilibrium.jl · L83`](../src/entropy/equilibrium.jl#L83) · [English](functions_en.md#fn-entropy-equilibrium-83) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-113"></a>

### `EquilibriumIncrement.rotations!`

压缩四臂测量面的占据，并按允许的循环平移生成候选位串。

```text
rotations!(s)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 含当前四臂和 `rot` 工作矩阵的窗口采样器。 |

**返回值与副作用**<br>
填充 `s.rot` 并返回 `nothing`。第 1 列是原位，后续每列循环右移一位。

[`src/entropy/equilibrium.jl · L113`](../src/entropy/equilibrium.jl#L113) · [English](functions_en.md#fn-entropy-equilibrium-113) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-132"></a>

### `EquilibriumIncrement.resample_mask!`

固定四臂，枚举相容的副本平移组合。按权重抽取平移，再以概率 λ 独立交换每个自由格点。

```text
resample_mask!(s)
```

| 参数 | 含义 |
| --- | --- |
| `s` | 当前窗口的采样器，包含平移候选缓存和预计算权重。 |

**返回值与副作用**<br>
更新 `s.base.shifts`、`s.mask` 及候选权重缓存，返回所有相容候选的总权重。没有正权重候选时抛出异常。

[`src/entropy/equilibrium.jl · L132`](../src/entropy/equilibrium.jl#L132) · [English](functions_en.md#fn-entropy-equilibrium-132) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-174"></a>

### `EquilibriumIncrement.sample!`

对一个窗口的一条链采样，按相容平移和自由格点的条件分布平均，估计交换数直方图。

```text
sample!(histogram, s::IncrementSampler, warmup, keep)
```

| 参数 | 含义 |
| --- | --- |
| `histogram` | 预先清零、长度为 `s.l+1` 的浮点向量。第 `k+1` 项对应交换数 `k`。 |
| `s` | 该链的可变窗口采样器。 |
| `warmup` | 统计前丢弃的轮数，取非负整数。 |
| `keep` | 用于平均的轮数，取正整数。 |

**返回值与副作用**<br>
推进并检查 `s`，将归一化的交换数分布写入 `histogram` 并返回该向量。

[`src/entropy/equilibrium.jl · L174`](../src/entropy/equilibrium.jl#L174) · [English](functions_en.md#fn-entropy-equilibrium-174) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-191"></a>

### `EquilibriumIncrement.contribution`

用同一批链向窗口两端重加权，估计该窗口的对数配分函数差。删链时同时重算左右两项以保留相关性。

```text
contribution(hist, g)
```

| 参数 | 含义 |
| --- | --- |
| `hist` | 形状为 `(l+1) × R` 的非负矩阵，每列是一条链的归一化交换数分布。 |
| `g` | `window_grid` 的一项，包含 `left`、`lambda` 和 `right`。 |

**返回值与副作用**<br>
返回增量 `S2 = log(Z_left/Z_right)`、标准误 `se` 和左右重加权有效比例 `ess_left`、`ess_right`。只有一条链时 `se` 为 `NaN`。

[`src/entropy/equilibrium.jl · L191`](../src/entropy/equilibrium.jl#L191) · [English](functions_en.md#fn-entropy-equilibrium-191) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-196"></a>

### `contribution → weight`

在 `contribution` 内计算从当前 λ 到窗口边界的权重比。

```text
weight(b, k)
```

| 参数 | 含义 |
| --- | --- |
| `b` | 目标左边界或右边界。 |
| `k` | 已交换的格点数，范围为 0 到 `l`。 |

**返回值与副作用**<br>
返回 `(b/λ)^k × ((1−b)/(1−λ))^(l−k)`。当指数为零时该幂按 1 计算。

[`src/entropy/equilibrium.jl · L196`](../src/entropy/equilibrium.jl#L196) · [English](functions_en.md#fn-entropy-equilibrium-196) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-201"></a>

### `contribution → f`

在 `contribution` 内计算完整样本或删链样本的对数比。

```text
f(x, y)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 左边界的重加权和。 |
| `y` | 同一批链在右边界的重加权和。 |

**返回值与副作用**<br>
返回 `log(x) − log(y)`。任一项非正时会报告直方图重叠不足。

[`src/entropy/equilibrium.jl · L201`](../src/entropy/equilibrium.jl#L201) · [English](functions_en.md#fn-entropy-equilibrium-201) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-205"></a>

### `contribution → ess`

在 `contribution` 内按交换数的边缘分布估计重加权的有效样本比例。

```text
ess(w)
```

| 参数 | 含义 |
| --- | --- |
| `w` | 从当前窗口到一个边界的权重比向量，按交换数 `0:l` 排列。 |

**返回值与副作用**<br>
返回 `E[w]²/E[w²]`，仅衡量权重集中程度，未校正链内自相关。

[`src/entropy/equilibrium.jl · L205`](../src/entropy/equilibrium.jl#L205) · [English](functions_en.md#fn-entropy-equilibrium-205) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-217"></a>

### `EquilibriumIncrement.increment`

将各独立窗口的对数增量相加，利用相邻边界相消求目标区域的熵。

```text
increment(hist::AbstractArray{<:Real, 3})
```

| 参数 | 含义 |
| --- | --- |
| `hist` | 形状为 `(l+1) × R × M` 的直方图数组。`hist[k+1,r,j]` 表示窗口 `j` 第 `r` 条链的归一化交换数概率。要求 `l ≥ 1`、`R ≥ 2`、`M ≥ 1`。 |

**返回值与副作用**<br>
返回总熵 `S2`、独立窗口方差相加后开根号所得的 `se`、最小有效比例 `min_ess_fraction` 和逐窗口结果 `rows`。

[`src/entropy/equilibrium.jl · L217`](../src/entropy/equilibrium.jl#L217) · [English](functions_en.md#fn-entropy-equilibrium-217) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-227"></a>

### `EquilibriumIncrement.weighted_histogram`

用加权直方图分析法（WHAM）自洽求解所有窗口的相对归一化常数，以零交换数为基准。

```text
weighted_histogram(H;tol=2e-13, maxiter=10000)
```

| 参数 | 含义 |
| --- | --- |
| `H` | 形状为 `(l+1) × M` 的窗口平均直方图。每列和为 1，合并后交换数 0 和 `l` 均须有正权重。 |
| `tol` | 各窗口归一化常数的最大对数变化量收敛阈值，默认 `2e-13`。 |
| `maxiter` | 迭代轮数上限，默认 10,000。 |

**返回值与副作用**<br>
收敛时返回熵 `S2` 和迭代次数 `it`。端点没有支持或迭代超限时抛出异常。

[`src/entropy/equilibrium.jl · L227`](../src/entropy/equilibrium.jl#L227) · [English](functions_en.md#fn-entropy-equilibrium-227) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

<a id="fn-entropy-equilibrium-260"></a>

### `EquilibriumIncrement.wham`

联合拟合各窗口直方图。每次从一个窗口删去一条链，并重新求解全部窗口，以估计误差。

```text
wham(hist::AbstractArray{<:Real, 3})
```

| 参数 | 含义 |
| --- | --- |
| `hist` | 非负、按链归一化的 `(l+1) × R × M` 数组，依次为交换数、链和窗口。要求 `l ≥ 1`、`R ≥ 2`、`M ≥ 1`，各窗口的链数相同。 |

**返回值与副作用**<br>
返回联合估计 `S2`、逐窗口删链方差合成的 `se` 及完整数据拟合的迭代次数 `iterations`。

[`src/entropy/equilibrium.jl · L260`](../src/entropy/equilibrium.jl#L260) · [English](functions_en.md#fn-entropy-equilibrium-260) · [↑ 本节](#equilibrium) · [↑ 目录](#index)

## 脚本附录

以下函数定义在独立脚本中。`using RydbergQMC` 只导入包的公开接口。例子中的 `energy` 和基准测试中的 `med` 等局部函数，随各自外层函数运行。

<a id="examples"></a>

## 22 · 示例脚本

[↑ 目录](#index) · [English](functions_en.md#examples)

[`entropy_example`](#fn-examples-entropy-5) · [`finite_example`](#fn-examples-finitet_example-5) · [`finite_example → energy`](#fn-examples-finitet_example-14) · [`report`](#fn-examples-report-4) · [`save_trace`](#fn-examples-report-9) · [`save_trace → x`](#fn-examples-report-30) · [`save_trace → y`](#fn-examples-report-31) · [`square_example`](#fn-examples-square-4) · [`square_example → pair`](#fn-examples-square-9) · [`zero_example`](#fn-examples-zerot_example-5) · [`zero_example → energy`](#fn-examples-zerot_example-14) · [`connected_stderr`](#fn-examples-observations-5) · [`connected_stderr → omitted_means`](#fn-examples-observations-11) · [`observations_example`](#fn-examples-observations-49) · [`observations_example → observe`](#fn-examples-observations-72) · [`observations_example → energy`](#fn-examples-observations-85) · [`pair_reference`](#fn-examples-observations-27) · [`save_observation_csv`](#fn-examples-observations-124) · [`save_observation_plot`](#fn-examples-observation_plot-4)

<a id="fn-examples-entropy-5"></a>

### `entropy_example`

示例脚本在八格点均匀周期环上运行动态 SWAP。相互作用按环上最短距离计算，固定种子为 311280000。

```text
entropy_example()
```

无需传入参数。

**返回值与副作用**<br>
打印投影幂、算法、从空区到半链的熵及标准误和各链往返次数，返回完整的 `renyi2_entropy` 结果。

[`examples/entropy.jl · L5`](../examples/entropy.jl#L5) · [English](functions_en.md#fn-examples-entropy-5) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-finitet_example-5"></a>

### `finite_example`

在 11 格点开链上运行有限温度 SSE，以 `β=0.7` 的精确对角化结果核对能量。

```text
finite_example(seed=114514)
```

| 参数 | 含义 |
| --- | --- |
| `seed` | 初始化 `Xoshiro` 的随机种子，默认 114514。 |

**返回值与副作用**<br>
打印峰值展开阶数、能量和激发密度的统计量。脚本参数 `--plot` 和 `--csv` 分别启用 SVG 和 CSV 输出。返回 `nothing`。

[`examples/finiteT_example.jl · L5`](../examples/finiteT_example.jl#L5) · [English](functions_en.md#fn-examples-finitet_example-5) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-finitet_example-14"></a>

### `finite_example → energy`

有限温示例的局部变换，供分块统计和累计能量曲线调用。

```text
energy(n)
```

| 参数 | 含义 |
| --- | --- |
| `n` | 当前样本集合的平均展开阶数。 |

**返回值与副作用**<br>
使用外层模型和逆温度返回总能量 `model.shift − n/β`。

[`examples/finiteT_example.jl · L14`](../examples/finiteT_example.jl#L14) · [English](functions_en.md#fn-examples-finitet_example-14) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-report-4"></a>

### `report`

示例脚本的 `ExampleReporting` 模块用此函数打印一行统计摘要。

```text
report(label, stats)
```

| 参数 | 含义 |
| --- | --- |
| `label` | 显示在行首的观测量名称。 |
| `stats` | 包含 `estimate`、`stderr`、`tau_int` 和 `ess` 的统计结果，通常来自 `block_stats`。 |

**返回值与副作用**<br>
将舍入后的估计值、标准误、积分自相关时间和有效样本数写入标准输出，返回 `nothing`。

[`examples/report.jl · L4`](../examples/report.jl#L4) · [English](functions_en.md#fn-examples-report-4) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-report-9"></a>

### `save_trace`

根据示例脚本的命令行参数，保存原始计数与累计能量，绘制含 ED 参考线的收敛曲线。

```text
save_trace(name, counts, transform, ed, blocksize)
```

| 参数 | 含义 |
| --- | --- |
| `name` | 输出文件名主干。使用 `zeroT` 时按投影示例处理，另一个示例用 `finiteT`。 |
| `counts` | 预热后保留的逐轮计数向量，按时间排列。 |
| `transform` | 把截至当前的计数平均值转换成总能量的函数。 |
| `ed` | 精确对角化得到的总能量参考值。 |
| `blocksize` | 图中相邻采样点的间隔，单位为保留样本数。绘图时须介于 1 和样本总数之间。 |

**返回值与副作用**<br>
在项目的 `results/` 中按 `--csv` 写逐样本 CSV，按 `--plot` 写 SVG。同名文件会被覆盖。返回 `nothing`。

[`examples/report.jl · L9`](../examples/report.jl#L9) · [English](functions_en.md#fn-examples-report-9) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-report-30"></a>

### `save_trace → x`

绘图局部函数，把已保留样本数映射到 SVG 横坐标。

```text
x(i)
```

| 参数 | 含义 |
| --- | --- |
| `i` | 横轴上的样本累计数，也可以是刻度位置。 |

**返回值与副作用**<br>
返回横坐标。零和最后一个绘图样本分别映射到 104 和 842。

[`examples/report.jl · L30`](../examples/report.jl#L30) · [English](functions_en.md#fn-examples-report-30) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-report-31"></a>

### `save_trace → y`

绘图局部函数，按含留白的能量范围将能量转换为 SVG 纵坐标。

```text
y(e)
```

| 参数 | 含义 |
| --- | --- |
| `e` | 曲线、参考线或纵轴刻度上的能量值。 |

**返回值与副作用**<br>
返回纵坐标。能量越高，坐标值越小。

[`examples/report.jl · L31`](../examples/report.jl#L31) · [English](functions_en.md#fn-examples-report-31) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-square-4"></a>

### `square_example`

示例脚本在 2 × 2 开边界阵列上比较全投影串长 4、16 和 64 的估计结果。

```text
square_example()
```

无需传入参数。

**返回值与副作用**<br>
打印边界能量、中点密度、对角两格点的联合占据及其标准误，最后打印 ED 基态能量。返回 `nothing`。

[`examples/square.jl · L4`](../examples/square.jl#L4) · [English](functions_en.md#fn-examples-square-4) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-square-9"></a>

### `square_example → pair`

方格示例中的局部观测函数，复用该链独有的缓冲区重建投影串中点。

```text
pair(c)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 当前投影链的 `Cell`，中点位置为 `c.M÷2`。 |

**返回值与副作用**<br>
返回布尔值，格点 1 和 4 都被占据时为真。样本均值估计 `⟨n₁n₄⟩`，未扣除单点均值乘积。

[`examples/square.jl · L9`](../examples/square.jl#L9) · [English](functions_en.md#fn-examples-square-9) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-zerot_example-5"></a>

### `zero_example`

零温示例在 11 格点开链上运行全长 1400 的投影 SSE，比较两种能量估计和 ED 基态能量。

```text
zero_example(seed=114514)
```

| 参数 | 含义 |
| --- | --- |
| `seed` | 初始化 `Xoshiro` 的随机种子，默认 114514。 |

**返回值与副作用**<br>
打印计数能量、中点密度和边界能量统计量。脚本参数 `--plot` 和 `--csv` 分别启用 SVG 和 CSV 输出。返回 `nothing`。

[`examples/zeroT_example.jl · L5`](../examples/zeroT_example.jl#L5) · [English](functions_en.md#fn-examples-zerot_example-5) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-zerot_example-14"></a>

### `zero_example → energy`

零温示例的局部变换，先对单体恒等算符数取平均，再应用非线性能量公式。

```text
energy(m)
```

| 参数 | 含义 |
| --- | --- |
| `m` | 当前样本集合中 `site_identity_count` 的均值，满足 `0 < m ≤ K`。 |

**返回值与副作用**<br>
以外层模型和全串长度 `K` 调用 `projector_energy`，返回总能量。

[`examples/zeroT_example.jl · L14`](../examples/zeroT_example.jl#L14) · [English](functions_en.md#fn-examples-zerot_example-14) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-5"></a>

### `connected_stderr`

对三个相关的观测量同步删块，估计连通关联 `Cᵢⱼ = ⟨nᵢnⱼ⟩ − ⟨nᵢ⟩⟨nⱼ⟩` 的标准误。

```text
connected_stderr(samples, i, j, blocksize)
```

| 参数 | 含义 |
| --- | --- |
| `samples` | 占据观测的原始样本，含按时间对齐的 `n_i` 和 `n_in_j`，形状分别为 `Niter × L` 和 `Niter × L × L`。 |
| `i` | 第一个格点编号，范围为 `1:L`。 |
| `j` | 第二个格点编号，范围为 `1:L`。 |
| `blocksize` | 每个连续块的样本数，取正整数。与在线统计使用相同块长，并保留至少两个完整块。 |

**返回值与副作用**<br>
舍去末尾不完整块，返回 `Cᵢⱼ` 的删块 jackknife 标准误。`stats.stderr.n_in_j[i,j]` 只描述未连通的 `⟨nᵢnⱼ⟩`。

[`examples/observations.jl · L5`](../examples/observations.jl#L5) · [English](functions_en.md#fn-examples-observations-5) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-11"></a>

### `connected_stderr → omitted_means`

`connected_stderr` 内的局部函数，用块和计算单个观测量的删块均值。

```text
omitted_means(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 按时间排列的标量序列，来自同一格点或格点对。完整块覆盖前 `used` 个样本。 |

**返回值与副作用**<br>
返回长度为 `nblocks` 的向量。第 `k` 项为删去第 `k` 块后的均值。

[`examples/observations.jl · L11`](../examples/observations.jl#L11) · [English](functions_en.md#fn-examples-observations-11) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-49"></a>

### `observations_example`

在七格点开链上演示 `:stats`、`:both` 与 `:samples`，用相同种子重放投影链，核对单格点序列。

```text
observations_example(seed=2026)
```

| 参数 | 含义 |
| --- | --- |
| `seed` | 有限温链的 `Xoshiro` 种子，默认 2026。投影链使用 `seed + 1`。 |

**返回值与副作用**<br>
打印两个系综的能量与 ED 参考值、密度、局域占据、关联及分块误差，比较两种有限投影长度。返回命名元组 `(; thermal, run, C)`，分别为带诊断的有限温结果、投影结果和投影中点的连通关联矩阵。

[`examples/observations.jl · L49`](../examples/observations.jl#L49) · [English](functions_en.md#fn-examples-observations-49) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-72"></a>

### `observations_example → observe`

投影示例的局部回调，将算符计数和中点占据观测合并到一个命名元组。

```text
observe(c)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 当前投影链借出的只读 `Cell`。 |

**返回值与副作用**<br>
返回 `m`、`n`、`n_i` 和 `n_in_j`，依次为单体恒等算符数、平均激发密度、局域占据向量和未连通的占据乘积矩阵。

[`examples/observations.jl · L72`](../examples/observations.jl#L72) · [English](functions_en.md#fn-examples-observations-72) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-85"></a>

### `observations_example → energy`

观测示例中用于 `block_stats` 的局部能量变换，每次删块后重新计算。

```text
energy(m)
```

| 参数 | 含义 |
| --- | --- |
| `m` | 完整块或删块后剩余样本的单体恒等算符平均数，满足 `0 < m ≤ params.M`。 |

**返回值与副作用**<br>
用外层模型和完整投影长度 `params.M` 调用 `projector_energy`，返回总能量。

[`examples/observations.jl · L85`](../examples/observations.jl#L85) · [English](functions_en.md#fn-examples-observations-85) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-27"></a>

### `pair_reference`

用小系统的稠密矩阵计算一对格点在投影中点或基态的精确参考值。

```text
pair_reference(lat, model, i, j; M=nothing)
```

| 参数 | 含义 |
| --- | --- |
| `lat` | 用于生成哈密顿量的格点图，至多 12 个格点。 |
| `model` | 相互作用矩阵与 `lat` 相同的 `SSEModel`。采用 SSE 基底下的翻转符号与 `model.shift`。 |
| `i` | 第一个格点的编号，在 `1:lat.L` 内。 |
| `j` | 第二个格点的编号，在 `1:lat.L` 内。 |
| `M` | 默认 `nothing`，取最低能量本征态。指定正偶数时从等振幅初态投影 `M÷2` 步。 |

**返回值与副作用**<br>
返回 `(; ni, nj, Q, C)`，依次为两点各自的激发概率、联合概率和连通关联。

[`examples/observations.jl · L27`](../examples/observations.jl#L27) · [English](functions_en.md#fn-examples-observations-27) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observations-124"></a>

### `save_observation_csv`

把观测示例的格点和格点对估计值保存为两张表。

```text
save_observation_csv(result, dir)
```

| 参数 | 含义 |
| --- | --- |
| `result` | `observations_example()` 的返回值，投影部分须保留原始序列以便同步删块。 |
| `dir` | 输出目录，不存在时自动创建。 |

**返回值与副作用**<br>
写入或覆盖 `sites.csv` 和 `pairs.csv`。前者含两个系综的单点统计，后者含投影中点的二阶矩、连通关联和各自标准误。返回路径 `(; sites, pairs)`。

[`examples/observations.jl · L124`](../examples/observations.jl#L124) · [English](functions_en.md#fn-examples-observations-124) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="fn-examples-observation_plot-4"></a>

### `save_observation_plot`

把七格点示例的局域激发概率和投影中点的连通关联画成两幅并列的图。

```text
save_observation_plot(result, path)
```

| 参数 | 含义 |
| --- | --- |
| `result` | `observations_example()` 的结果。图例采用示例的 `β=2` 与 `M=256`。 |
| `path` | SVG 文件的目标路径。 |

**返回值与副作用**<br>
创建父目录，写入或覆盖图像，返回 `path`。左图误差棒为一个分块标准误，右图颜色标尺为 `−0.25` 到 `0.25`。

[`examples/observation_plot.jl · L4`](../examples/observation_plot.jl#L4) · [English](functions_en.md#fn-examples-observation_plot-4) · [↑ 本节](#examples) · [↑ 目录](#index)

<a id="bench"></a>

## 23 · 基准与验证脚本

[↑ 目录](#index) · [English](functions_en.md#bench)

[`include`](#fn-benchmark-benchmarks-17) · [`read_count`](#fn-benchmark-benchmarks-22) · [`measure`](#fn-benchmark-benchmarks-23) · [`measure → med`](#fn-benchmark-benchmarks-34) · [`benchmark`](#fn-benchmark-benchmarks-39) · [`validate`](#fn-benchmark-validate-5) · [`validate → transform`](#fn-benchmark-validate-13)

<a id="fn-benchmark-benchmarks-17"></a>

### `include`

仅当基准脚本指定旧版源码路径时，才在独立的 `ThermalAPI` 和 `ProjectorAPI` 模块中动态定义这个加载函数。

```text
include(p)
```

| 参数 | 含义 |
| --- | --- |
| `p` | 旧版入口脚本内部需要加载的 Julia 文件路径。 |

**返回值与副作用**<br>
使用 `Base.include` 在对应模块内执行文件并返回最后一个表达式的值。

[`benchmark/benchmarks.jl · L17`](../benchmark/benchmarks.jl#L17) · [English](functions_en.md#fn-benchmark-benchmarks-17) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-benchmarks-22"></a>

### `read_count`

性能基准脚本的轻量观测回调，仅读取已缓存的计数。

```text
read_count(c)
```

| 参数 | 含义 |
| --- | --- |
| `c` | 当前有限温或零温 SSE 组态。 |

**返回值与副作用**<br>
返回 `c.n`，有限温时为展开阶数，零温时为单体恒等算符数。

[`benchmark/benchmarks.jl · L22`](../benchmark/benchmarks.jl#L22) · [English](functions_en.md#fn-benchmark-benchmarks-22) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-benchmarks-23"></a>

### `measure`

基准脚本先用 10 步预编译，再分别计时多次运行。每次计时前回收内存并重设随机种子。

```text
measure(label, f)
```

| 参数 | 含义 |
| --- | --- |
| `label` | 输出行中的测试名称。 |
| `f` | 接收步数的函数。应返回长度等于步数且全部元素有限的结果。 |

**返回值与副作用**<br>
按脚本的 `STEPS` 和 `REPEATS` 打印每轮微秒数及每次运行分配的字节数的中位值，返回 `nothing`。

[`benchmark/benchmarks.jl · L23`](../benchmark/benchmarks.jl#L23) · [English](functions_en.md#fn-benchmark-benchmarks-23) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-benchmarks-34"></a>

### `measure → med`

计时函数内部按顺序统计量选取代表值。

```text
med(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 非空的耗时或已分配字节数向量。 |

**返回值与副作用**<br>
返回排序后第 `cld(length(x),2)` 项。样本数为偶数时取中间两项中的较小值。

[`benchmark/benchmarks.jl · L34`](../benchmark/benchmarks.jl#L34) · [English](functions_en.md#fn-benchmark-benchmarks-34) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-benchmarks-39"></a>

### `benchmark`

脚本入口，依次测试 11 格点开链的有限温和零温 SSE。命令行可按顺序给出步数、重复次数和旧版源码根目录，前两项默认 1000 和 5。

```text
benchmark()
```

无需传入参数。

**返回值与副作用**<br>
打印 Julia 环境、线程数和两组性能统计，返回 `nothing`。加载脚本即执行。

[`benchmark/benchmarks.jl · L39`](../benchmark/benchmarks.jl#L39) · [English](functions_en.md#fn-benchmark-benchmarks-39) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-validate-5"></a>

### `validate`

验证脚本对 11 格点开链运行四条独立链，与精确对角化比较能量，并检查不同块长对应的统计误差。

```text
validate(projector)
```

| 参数 | 含义 |
| --- | --- |
| `projector` | 布尔开关。`true` 选零温投影 SSE，`false` 选逆温度 0.7 的有限温 SSE。 |

**返回值与副作用**<br>
打印每条链的能量、三种块长的标准误、密度及误差，以及四链能量均值和链间标准误。返回 `nothing`。加载脚本会将 BLAS 设为单线程并执行两种模式。

[`benchmark/validate.jl · L5`](../benchmark/validate.jl#L5) · [English](functions_en.md#fn-benchmark-validate-5) · [↑ 本节](#bench) · [↑ 目录](#index)

<a id="fn-benchmark-validate-13"></a>

### `validate → transform`

验证脚本中的局部函数，根据当前模拟类型为 `block_stats` 提供能量变换。

```text
transform(x)
```

| 参数 | 含义 |
| --- | --- |
| `x` | 零温时为单体恒等算符数的正均值，有限温时为平均展开阶数。 |

**返回值与副作用**<br>
按 `projector` 开关分别调用 `projector_energy` 或 `finite_energy`，返回总能量。

[`benchmark/validate.jl · L13`](../benchmark/validate.jl#L13) · [English](functions_en.md#fn-benchmark-validate-13) · [↑ 本节](#bench) · [↑ 目录](#index)
