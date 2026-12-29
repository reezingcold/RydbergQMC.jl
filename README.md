# RydbergQMC.jl

[English](#english) · [中文](#中文) · [1D tutorial](doc/example_en.md) · [一维链示例](doc/example_cn.md)

## English

RydbergQMC.jl simulates Rydberg atom arrays using stochastic series expansion (SSE) quantum Monte Carlo with line-cluster updates. Use finite-temperature SSE for thermal averages or projector SSE for ground-state observables. The package supports open chains, open rectangular arrays, and custom pair interactions.

### Installation

Use Julia 1.10 or later in the 1.x series. The package and examples use only Julia standard libraries. The examples below were tested with Julia 1.13.0.

Run the following in the Julia REPL to install RydbergQMC.jl in the active environment.

```julia
using Pkg
Pkg.add(url="https://github.com/reezingcold/RydbergQMC.jl.git")
using RydbergQMC
```

### First calculation

Run this example in the same Julia session. It compares the total energy of a seven-atom open chain with exact diagonalization (ED) at two temperatures. The second argument of `rydberg_chain_obc` is the nearest-neighbor interaction energy. All pairs interact with a $1/r^6$ dependence.

```julia
using RydbergQMC, Random

Ω, δ, β = 1.0, 2.0, 2.0
lat = rydberg_chain_obc(7, Ω * 1.4^6)
model = SSEModel(lat; Ω, δ, ϵ=0.01)

pT = (M=256, warmup=4_000, Niter=16_000)
orders = finite_temperature_sse(model, β, pT, expansion_order;
                                rng=Xoshiro(101), cutoff=:error)
ET = block_stats(orders; blocksize=500, transform=x -> finite_energy(model, β, x))
@show ET.estimate ET.stderr exact_energy(lat, Ω, δ; β)

p0 = (M=1084, warmup=4_000, Niter=16_000)
edges = zero_temperature_sse(model, p0, boundary_energy; rng=Xoshiro(102))
E0 = block_stats(edges; blocksize=500)
@show E0.estimate E0.stderr exact_energy(lat, Ω, δ)
```

The ED energies are approximately **−7.86930** at $\beta=2$ and **−8.22376** in the ground state. `stderr` gives the block jackknife standard error. The built-in dense ED routine supports up to 12 sites.

| Method | Meaning of `M` | What to check |
|---|---|---|
| Finite temperature | Maximum expansion order | Increase `M` if the order approaches the cutoff. With `cutoff=:error` the run fails at 95% of `M`. |
| Zero-temperature projection | Full even projector length | Double `M` and check convergence of the energy, densities, and correlations. Measure occupations at the midpoint. |

### Second Rényi entropy

For a zero-temperature half-chain estimate, use the model defined above.

```julia
r = renyi2_entropy(model; seed=17, profile=true)
@show r.S2 r.stderr r.purity
```

Choose `method=:dynamic` (default), `:swap`, `:equilibrium` or `:endpoint`.
See [subsystems, sampling options and saved endpoints](doc/entropy_en.md) and the [ring example](examples/entropy.jl).

### Examples and validation

If you have a local copy of the repository, run these scripts from its root directory.

```sh
julia --project=. examples/finiteT_example.jl --plot --csv
julia --project=. examples/zeroT_example.jl --plot --csv
julia --project=. examples/square.jl
```

The chain examples write an SVG plot and a CSV count trace to `results/`. Omit both flags to print summaries only. The square example compares projector lengths.

- [1D tutorial](doc/example_en.md) builds the interaction matrix and uses four threads to run eight independent chains, measure site occupations, and estimate connected correlations.
- [Simulation guide](doc/guide.en.md) explains the model, update rules, estimators, and uncertainty analysis.
- [Four-chain validation](benchmark/validate.jl) compares 11-site runs with ED. See the [saved results](doc/validation.txt), [physics tests](test/physics.jl), and [performance benchmark](benchmark/benchmarks.jl).

**Upgrading older scripts.** Both legacy sampling entry points remain available. Treat callback arguments as read-only. For the projector count estimator, average `site_identity_count` first, then call `projector_energy` with the full even length. Remove the old `+1` adjustments to the count and length.

---

## 中文

RydbergQMC.jl 用随机级数展开（SSE）量子蒙特卡洛方法模拟 Rydberg 原子阵列，采用线团簇更新。有限温度 SSE 用于计算热平衡平均值，零温投影 SSE 用于计算基态观测量。支持一维开链、二维开边界矩形阵列和自定义原子对相互作用。

### 安装

请使用 Julia 1.x 系列中的 1.10 或更高版本。程序包和示例只依赖 Julia 标准库。下面的示例已在 Julia 1.13.0 上测试。

在 Julia 交互环境中运行以下代码，将 RydbergQMC.jl 安装到当前环境。

```julia
using Pkg
Pkg.add(url="https://github.com/reezingcold/RydbergQMC.jl.git")
using RydbergQMC
```

### 第一次计算

安装后，在同一个 Julia 会话中运行以下代码。这个例子计算 7 个原子的开链在有限温度和零温下的总能量，并与精确对角化（ED）比较。`rydberg_chain_obc` 的第二个参数是最近邻相互作用能量，所有原子对的相互作用都按 $1/r^6$ 衰减。

```julia
using RydbergQMC, Random

Ω, δ, β = 1.0, 2.0, 2.0
lat = rydberg_chain_obc(7, Ω * 1.4^6)
model = SSEModel(lat; Ω, δ, ϵ=0.01)

pT = (M=256, warmup=4_000, Niter=16_000)
orders = finite_temperature_sse(model, β, pT, expansion_order;
                                rng=Xoshiro(101), cutoff=:error)
ET = block_stats(orders; blocksize=500, transform=x -> finite_energy(model, β, x))
@show ET.estimate ET.stderr exact_energy(lat, Ω, δ; β)

p0 = (M=1084, warmup=4_000, Niter=16_000)
edges = zero_temperature_sse(model, p0, boundary_energy; rng=Xoshiro(102))
E0 = block_stats(edges; blocksize=500)
@show E0.estimate E0.stderr exact_energy(lat, Ω, δ)
```

ED 给出的有限温度内能（$\beta=2$）约为 **−7.86930**，基态能量约为 **−8.22376**。`stderr` 是分块 jackknife 标准误。内置稠密 ED 最多支持 12 个格点。

| 方法 | `M` 的含义 | 收敛检查 |
|---|---|---|
| 有限温度 | 展开阶数的上限 | 阶数接近上限时增大 `M`。设置 `cutoff=:error` 后，达到上限的 95% 时会报错。 |
| 零温投影 | 整条投影串的长度，必须为正偶数 | 将 `M` 加倍，分别检查能量、密度和关联是否稳定。占据数在投影串中点测量。 |

### 二阶 Rényi 纠缠熵

沿用上面定义的模型，一次调用即可计算零温半链纠缠熵。

```julia
r = renyi2_entropy(model; seed=17, profile=true)
@show r.S2 r.stderr r.purity
```

可选 `method=:dynamic`（默认）、`:swap`、`:equilibrium` 或 `:endpoint`。
详见[子系统选择、采样参数与端点复用](doc/entropy_cn.md)和[周期链示例](examples/entropy.jl)。

### 示例与验证

如果已有仓库的本地副本，可在仓库根目录运行以下示例脚本。

```sh
julia --project=. examples/finiteT_example.jl --plot --csv
julia --project=. examples/zeroT_example.jl --plot --csv
julia --project=. examples/square.jl
```

两个一维链示例会在 `results/` 下写入 SVG 曲线和 CSV 计数序列。省略两个选项时只打印摘要。方格示例用于比较不同投影长度。

- [一维链完整示例](doc/example_cn.md) 从相互作用矩阵开始，用 4 个线程运行 8 条独立链，测量逐格点激发概率和连通关联。
- [中文模拟手册](doc/guide.zh-CN.md) 介绍模型、更新规则、测量公式和误差分析。
- [四条独立链的验证脚本](benchmark/validate.jl) 将 11 个格点的结果与 ED 对照。另见[验证记录](doc/validation.txt)、[物理测试](test/physics.jl)和[性能基准](benchmark/benchmarks.jl)。

**迁移旧脚本时**，两个旧采样入口仍可用。观测回调应只读访问传入的组态。用计数法计算投影能量时，先对 `site_identity_count` 求平均，再以完整偶数串长调用 `projector_energy`。请去掉旧代码中对计数和串长的 `+1` 修正。

## Reference · 参考文献

Ejaaz Merali, Isaac J. S. De Vlugt, and Roger G. Melko, [Stochastic Series Expansion Quantum Monte Carlo for Rydberg Arrays](https://arxiv.org/abs/2107.00766v3).
