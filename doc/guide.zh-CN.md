# RydbergQMC.jl · 中文模拟手册

[English guide](guide.en.md) · [项目主页](../README.md) · [四条独立链的原始结果](validation.txt)

给定逆温度 β，计算热平衡性质时使用**有限温度 SSE**。研究基态时使用**零温投影 SSE**，逐步增加投影长度，直到目标观测量在误差范围内稳定。两种算法的相邻样本都可能相关。本手册给出的能量均为全系统总能量，求每原子能量时再除以格点数 L。

## 1. 运行与自检

从项目根目录运行以下命令。项目声明兼容 Julia 1.10 及以上版本，本次验证环境为 macOS ARM64、Julia 1.13.0。项目依赖 Julia 标准库 Random、LinearAlgebra 和 SparseArrays。观测示例还使用标准库 Printf，绘图无需安装额外的包。

```sh
julia --project=. test/runtests.jl
julia --project=. examples/finiteT_example.jl --plot --csv
julia --project=. examples/zeroT_example.jl --plot --csv
julia --project=. examples/square.jl
julia --project=. examples/observations.jl --csv --plot
```

第一条命令直接执行测试。也可以使用 Julia 的标准包测试命令 `julia --project=. -e 'using Pkg; Pkg.test()'`。`finiteT` 和 `zeroT` 示例支持 `--plot` 和 `--csv`，分别在 `results/` 下输出 SVG 曲线和包含样本序号、计数、累计平均能量、ED 参考值的 CSV。文件名为 `finiteT` 或 `zeroT`。重复使用相同参数运行会覆盖对应的示例输出。二维示例在终端输出不同投影长度的结果。[观测示例](observations_cn.md) 会在 `results/observations/` 下生成两张 CSV 表格和一幅 SVG 图。

## 2. 哈密顿量与晶格

占据数基底中的哈密顿量为

$$
H=\frac{\Omega}{2}\sum_i\sigma_i^x-\delta\sum_i n_i+
  \sum_{i\textless j} V_{ij}n_i n_j,\qquad n_i\in\{0,1\}.
$$

精确对角化（ED）保留横场正号。SSE 采用 [Merali 等人的论文](https://arxiv.org/abs/2107.00766v3) 式 (13) 的幺正变换，使横场项变号。能谱和占据数保持不变，测量横向自旋分量时需要对观测算符做一致的变换。以晶格间距为长度单位，Ω、δ 和 V 使用相同能量单位，β 的单位为能量的倒数。

| 接口 | 含义 |
|---|---|
| `rydberg_chain_obc(L, V)` | 一维开边界链，所有原子对的相互作用按 V/r⁶ 衰减 |
| `rydberg_square_obc(nx, ny, V)` | 二维矩形开边界阵列，坐标从 1 开始，编号为 x + (y−1)nx |
| `lat = Lattice(L)`，随后调用 `add_bond!(lat, i, j, v)` | 每次增加一条无向键，未添加的相互作用为零。自环和重复键会报错 |
| `SSEModel(lat; Ω, δ, ϵ=0.01)` | 保存相互作用矩阵副本、能量常数、键权重和别名采样表。改变晶格后应重建模型 |
| `Hamiltonian(lat, Ω, δ)` | 返回稠密矩阵，格点 1 对应基底编号的最高位 |
| `exact_energy(lat, Ω, δ; β=Inf)` | 返回基态能量或给定有限 β 的内能。稠密 ED 限制为 L ≤ 12 |

按原子对分配失谐的 SSE 实现要求 L ≥ 2，δ 有限，Ω ≥ 0，ϵ ≥ 0。有限温度要求 0 < β < ∞，支持 Ω=0 的经典极限。投影算法要求 Ω > 0。Ω 很小或某些局部构型权重接近零时，采样可能需要更长时间才能充分混合。

## 3. 有限温度

在项目根目录运行 `julia --project=.`，再执行下例。这段代码在同一条链上测量展开阶数和激发密度。

```julia
using RydbergQMC, Random
lat = rydberg_chain_obc(6, 2.0)
m = SSEModel(lat; Ω=1.5, δ=0.8, ϵ=0.01)
p = (M=96, warmup=2_000, Niter=20_000, thin=1)
β = 1.0
run = finite_temperature_sse(m, β, p, (expansion_order, density);
    rng=Xoshiro(42), return_info=true, cutoff=:error)
E = block_stats(run.data[:,1]; blocksize=250, transform=n -> finite_energy(m, β, n))
ρ = block_stats(run.data[:,2]; blocksize=250)
@show E.estimate E.stderr ρ.estimate run.peak_count exact_energy(lat, m.Ω, m.δ; β)
```

有限温度使用虚时间周期边界。M 是最大展开阶数，展开阶数 $n_{\rm op}$ 统计除填充单位算符以外的所有顶点。恢复算符分解中的常数 S 后，物理内能为 $E_\beta=S-\langle n_{\rm op}\rangle/\beta$。热平衡迹具有虚时间平移对称性，内置密度函数使用起始时间片。

热化后如果最大阶数达到 M 的 95%，程序默认发出警告。设置 `cutoff=:error` 可让这类运行直接报错，专门测试截断时可以使用 `:ignore`。这个阈值只用于预警。应增大 M 重算以检查截断误差。有限温度下，降低温度需要增大 β。

## 4. 零温投影与两种能量估计

```julia
using RydbergQMC, Random
lat = rydberg_chain_obc(6, 2.0)
m = SSEModel(lat; Ω=1.5, δ=0.8, ϵ=0.01)
K = 160
p = (M=K, warmup=2_000, Niter=20_000)
data = zero_temperature_sse(m, p, (site_identity_count, density, boundary_energy);
    rng=Xoshiro(43))
ratio = block_stats(data[:,1]; blocksize=250, transform=x -> projector_energy(m, K, x))
middle = block_stats(data[:,2]; blocksize=250)
edge = block_stats(data[:,3]; blocksize=250)
@show ratio.estimate ratio.stderr middle.estimate edge.estimate edge.stderr
@show exact_energy(lat, m.Ω, m.δ)
```

**代码传入的 M 是整条算符串的偶数长度 K**，对应论文写法中的 2M。中点左右各有 K/2 次投影，两端采用符号变换后基底中的等振幅试探态。可选参数 `initial` 仅指定马尔可夫链的起始占据，不会把试探态固定成这一组态。密度等对角观测量应取虚时间中点，内置 `density` 会自动选择。

记 $a=LΩ/2$，$S=a+\sum_{i<j} C_{ij}$，$A=SI-U^\dagger H U$，$Z_k=\langle +|A^k|+\rangle$。这里 $|+\rangle$ 是每个格点等振幅叠加态的直积。

| 测量量 | 对应的系综平均 |
|---|---|
| 站点对角单位算符的真实个数 m | $\langle m\rangle_K=Ka Z_{K-1}/Z_K$。先对 m 取平均再调用 `projector_energy`，目标为 $S-Z_K/Z_{K-1}$ |
| `boundary_energy(c)` | 在左边界组态上求变换后哈密顿量的行和 $-a-δ\sum_i n_i+\sum_{i<j}V_{ij}n_in_j$。其平均为 $S-Z_{K+1}/Z_K$，等于中点投影态的瑞利商 |

第一条恒等式可通过标记并删除一个站点对角单位算符来推导。每条长度 K−1 的串有 K 个插入位置，每个位置对所有格点求和后权重为 a。论文式 (23)–(24) 的 q=m+1 同时改变了权重分布。直接给 K 步样本的计数和串长分别加一会带来偏差。保留 m=0 的样本，先求计数均值，再计算一次能量。若总体均值或某个删块均值为零，无法计算倒数，可增加有效样本或使用边界能量。

有限 K 时两种估计量可以不同。例如 2×2 方格取 V=1.2、Ω=1.5、δ=−0.65、ϵ=0.05、K=4，独立矩阵计算给出计数法 −1.17177，边界法 −1.28987，精确基态能量 −1.71109。[方格示例](../examples/square.jl) 继续将 K 增大到 16 和 64，便于观察收敛。

## 5. 采样参数、回调与误差估计

| 参数 | 含义 |
|---|---|
| `M`、`Niter` | 均为正整数。Niter 为最终保留的样本数 |
| `warmup=0`、`thin=1` | 总轮数为 warmup + Niter × thin，第一条记录在 warmup + thin 轮后取得 |
| `rng`、`initial` | 每条链使用独立随机数生成器。默认随机初态，也可以传入长度为 L 的布尔向量 |
| `return_info=true` | 返回 data、warmup、thin、sweeps、peak_count 和 near_cutoff。截断警告仅适用于有限温度 |
| `check_every=k` | 每 k 轮验证一次组态，包括热化期。零表示不检查 |
| `copy_cell=true` | 每个保留样本复制一次初态和算符串，模型表依然只读共享 |

[`observe` 完整示例](observations_cn.md) 用同一批七格点数据比较三种输出格式，并演示如何选择块长、检验投影偏差和导出图表。

### 选择回调函数

两种 SSE 采样函数都会对每个保留样本调用一次 `observe(c)`。默认回调接收链的当前组态，组态和模型都应只读访问。若要跨轮保存组态，请保存 `copy(c)`。同一个样本的所有回调接收同一份组态。

| 单个回调 | 一次测量的量 | `output=:samples` 时的尺寸 |
|---|---|---|
| `n` 或 `density` | 所有格点的平均占据 | `(Niter,)` |
| `n_i` | 每个格点的占据 | `(Niter, L)` |
| `c -> n_i(c, i)` | 第 `i` 个格点的占据 | `(Niter,)` |
| `n_in_j` | 所有格点对的占据乘积，含对角线 | `(Niter, L, L)` |
| `c -> n_in_j(c, i, j)` | 一对格点的占据乘积 | `(Niter,)` |
| `occupation_observables` | 读取一次占据态，同时得到平均密度、占据向量和乘积矩阵 | 命名元组，字段 `n`、`n_i`、`n_in_j` 的尺寸同上 |

格点编号从 1 开始。`n(c)` 是空间平均占据，旧字段 `c.n` 是算符计数。内置占据函数在有限温度取起始时间片，零温取投影串中点。若要选用其他时间片，可调用 `state_at(c, p)` 获取经过 `p` 个算符后的占据态，其中 `0 ≤ p ≤ c.M`。重复测量时可通过 `state_at!(buf, c, p)` 复用长度为 `L` 的布尔数组。

直接调用 `occupation_observables(c)` 时，布尔矩阵 `n_in_j` 在访问元素时从向量 `n_i` 读取占据并计算乘积。请只读访问这两个字段。

单个回调可以返回 `Real` 标量、实数向量或矩阵，也可以返回由这些量组成的嵌套 `NamedTuple`。每次测量的字段名、顺序和尺寸要保持一致。参与统计的观测值必须有限。例如零温下用 `c -> (energy=boundary_energy(c), sites=n_i(c))` 同时测量标量和向量。若传入**由 `k` 个回调函数组成的元组或向量**，每个函数都须返回标量，样本矩阵的尺寸为 `Niter × k`。

### 选择输出方式

- `output=:samples`（默认）返回全部 `Niter` 个样本。数组元素为 `Float64`，第一维为样本编号。命名元组保留原字段名。
- `output=:stats` 在线统计。`mean`、`std`、`stderr`、`tau_int`、`ess` 各自保持单次观测的结构和尺寸。传入多个标量回调时，每项统计量都是长度为 `k` 的向量。
- `output=:both` 返回 `(; samples, stats)`。使用 `return_info=true` 时，所选输出放在 `.data` 下，例如 `result.data.stats.mean`。

关键字 `blocksize` 只影响统计，默认为 `isqrt(params.Niter)`。块长 `b` 为正整数，至少要能分出两个完整块。只有前 `b * (params.Niter ÷ b)` 个样本参与统计，原始样本中仍保留末尾不足一块的部分。统计结果还给出块长 `blocksize`、完整块数 `nblocks`、参与统计的样本数 `used` 和舍弃数 `discarded`。保存全部 `n_in_j` 样本，仅数组元素就需 `8 * params.Niter * L^2` 字节。不需要完整序列时可选 `:stats`。

以 2×2 方格为例，先测量第 1 和第 4 个格点同时被激发的概率，再测量所有格点及格点对，计算连通关联矩阵。

```julia
using RydbergQMC, Random
square = SSEModel(rydberg_square_obc(2, 2, 1.2); Ω=1.5, δ=-0.65)
params = (M=64, warmup=500, Niter=10_000)
pair = zero_temperature_sse(square, params, c -> n_in_j(c, 1, 4);
                            rng=Xoshiro(52), output=:both, blocksize=200)
@show pair.stats.mean pair.stats.std pair.stats.stderr
@show block_stats(pair.samples; blocksize=200)

r = zero_temperature_sse(square, params, occupation_observables;
                         rng=Xoshiro(53), output=:stats, blocksize=200)
C = r.mean.n_in_j .- r.mean.n_i * r.mean.n_i'
@show r.mean.n r.mean.n_i r.stderr.n_i C[1,4]
```

`r.mean.n_in_j` 估计的是未连通的二阶矩 $\langle n_i n_j\rangle$。占据数只有 0 和 1，所以矩阵的对角线等于 `r.mean.n_i`。`r.stderr.n_in_j` 只描述这个二阶矩的标准误。估计 `C` 的误差时，应在每次 jackknife 删样后重新计算两个矩和连通关联。[一维链示例](example_cn.md) 每次删去一整条独立链，[观测量脚本](../examples/observations.jl) 则在单链中每次删去一个完整块。完整参数说明见[函数参考](functions_cn.md)。

需要自己控制每一步时，调用 `s = thermal_sampler(m, β, M; rng)` 或 `s = projector_sampler(m, K; rng)`。每次 `sweep!(s)` 返回更新后的当前组态，`check(s.cell)` 验证其合法性。并行跑链时，每条链应使用自己的采样器和测量缓冲区。

### 理解统计结果

`mean` 是所有完整块中样本的均值。`std` 是单次观测值的样本标准差，计算方差时的分母为 `used - 1`。`stderr` 是块均值的样本标准差除以完整块数的平方根。实际分析中应比较多个块长下的结果，并保留足够多的块以获得稳定的误差估计。

对保存的标量序列调用 `block_stats(samples; blocksize, transform)`，可以尝试其他块长或分析非线性变换。`estimate` 是对均值施加变换后的结果，`stderr` 来自逐次删去一个整块的 jackknife，每次删块后都会重算变换。`std`、`tau_int` 和 `ess` 描述变换前的原始观测量。默认块长为 `isqrt(length(samples))`，同样只统计完整块。用 `used` 和 `discarded` 查看参与统计和被舍弃的样本数。

对原始观测量，$\tau_{int}\approx b\,\mathrm{var}(\bar x_b)/(2\,\mathrm{var}(x))$，单位为保留样本间隔，有效样本数 $ESS=N_{used}/(2\tau_{int})$。独立样本的 τ 约为 0.5。负相关时 ESS 可以超过保留样本数。常数序列无法给出有效的相关时间。用 `autocorrelation(x, maxlag)` 查看从 0 到 maxlag 的归一化自相关。误差很小时，仍需检查不同初态及更长热化时间下的结果。

## 6. 算法实现和旧代码迁移

按论文式 (14)–(19)，使用 d=δ/(L−1) 将失谐分摊到**全部无序原子对**，包括相互作用为零的原子对。00、01、10、11 四种状态的键权重依次为 $C,C+d,C+d,C+2d-V$，其中 $C=|\min(0,d,2d-V)|+ϵ|\min(d,2d-V)|$。站点对角单位算符和翻转算符的权重均为 Ω/2。

- `Model.jl` 预先计算权重、对数权重和 Walker–Vose 别名表。每次抽取候选位置的复杂度为 O(1)。零温连续拒绝 32 次后改为扫描同一个条件分布，扫描复杂度为 O(L²)，避免长时间等待。
- `Cell.jl` 仅保存初态和带类型的算符事件。`Updates.jl` 为每个格点建立按虚时间排序的事件列表，沿线翻转只访问与当前格点相连的键。算符串与缓冲区占用 O(M+L) 空间，另有 O(L²) 的原子对表。当平均拒绝次数有界时，一轮更新的典型复杂度为 O(M+L)。
- 有限温度对角插入和删除同时乘 7/8，避免某些整数提议总权重下出现确定性交替。每条线段独立以 1/2 概率提议翻转。对已提议的线段，仅在同一组受影响的键上累加 log(新权重)−log(旧权重)，再按 Metropolis 规则决定是否接受。这两个对称因子都保留局部详细平衡。有限温度跨越首尾的线段只处理一次，零温线段在开放边界终止。
- `Sampling.jl` 统一热化、采样和观测流程。`Analysis.jl` 提供分块统计和自相关函数。ED 的相互作用按无序原子对只求和一次。

原来的 `finite_temperature_sse(lat, model_params, sampling_params, observe)` 及对应的 `zero_temperature_sse` 仍可使用。两个旧 include 入口现在加载同一个模块。`c.n` 保留了原有的两种含义，推荐改用 `expansion_order` 和 `site_identity_count`。通过 `c.ops[p].kind` 区分 `Padding`、`Site`、`Flip`、`Bond`。兼容读取 `c[p]` 和 `c.slices` 时会临时生成快照，频繁调用会增加开销，修改快照也不会改变采样状态。直接构造旧版可变 CellSlice 或调用内部更新函数的代码需要迁移。旧版更新和 ED 程序生成的定量数据建议重新计算。

## 7. 数值验证与性能

```sh
julia --project=. benchmark/validate.jl
julia --project=. benchmark/benchmarks.jl 1000 5
```

11 个原子的开边界链取 V=15.625。每种温度运行四条独立链，随机种子为 114514、71、109、523，初态分别为随机、全空和两种交错排列。每条链先热化 8,000 轮，保留 72,000 轮。下表误差为四条链的能量估计值之间的标准误。[详细运行结果](validation.txt) 同时列出了块长 500、1000 和 2000 时的误差。

| 模拟方式 | 参数 | QMC 总能量 | ED |
|---|---|---:|---:|
| 有限温度 | Ω=V/1.2⁶，δ=3Ω，ϵ=0.01，β=0.7，M=300 | −97.75164 ± 0.05052 | −97.76297 |
| 零温计数法 | Ω=V/1.4⁶，δ=2Ω，ϵ=0.001，K=1400 | −25.50796 ± 0.02783 | −25.51170 |

以下两张图展示种子 114514 的单链累计能量，虚线为 ED 基准。判断收敛时还应比较不同链和分块结果。

![有限温度累计总能量](figures/finiteT.svg)

![零温投影累计总能量](figures/zeroT.svg)

性能测试在同一台电脑上以单线程运行，仅测量计数。排除首次编译，每次运行 1,000 轮，重复五次取中位数。计时包含模型初始化和输出数组，字节数为一次完整运行中的累计分配量。

| 版本 | 有限温度 μs/轮 | 零温 μs/轮 | 有限温度分配字节 | 零温分配字节 |
|---|---:|---:|---:|---:|
| 重构前的本地初步修复版 | 165.176 | 810.129 | 263,695,040 | 1,205,238,192 |
| 重构版 | 4.106 | 20.252 | 55,472 | 162,816 |

这些数字反映每轮用时。单位时间的有效样本数还取决于观测量及其自相关。测试覆盖独立构造的小系统矩阵、双原子纯横场、相互作用链、负失谐二维方格、周期与开放边界、零驱动经典极限、接口和统计诊断。用于新的几何和参数之前，仍建议单独验证。
