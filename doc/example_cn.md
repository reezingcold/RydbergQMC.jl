# 一维 Rydberg 原子链的相互作用矩阵与多线程蒙卡采样

用 7 个原子的开边界链做一次完整计算。先用有限温度和零温投影 SSE 分别算总能量，与精确对角化（ED）核对。再用 4 个 Julia 线程跑 8 条独立的蒙卡链，测量每个格点的激发概率和完整的连通关联矩阵。

在终端进入含 `Project.toml` 的项目根目录。如果项目在桌面，可以先执行 `cd ~/Desktop/RydbergQMC`。用下面的命令**直接运行整篇示例**，无需另存文件。

````sh
awk '/^```julia$/ {emit=1; next} /^```$/ {emit=0} emit' doc/example_cn.md |
    julia --project=. --threads=4 -
````

想边读边改，可以在项目根目录执行 `julia --project=. --threads=4`，依次粘贴下文的 Julia 代码块。也可以将这些代码块按顺序保存为 `chain.jl`，再用 `julia --project=. -t 4 chain.jl` 运行。所有示例只依赖项目和 Julia 标准库。

## 1. 定义相互作用矩阵

原子间距为 $a$，格点从 1 开始编号。取 $\Omega=1$、$R_b/a=1.4$、$\delta/\Omega=2$，在这组参数下，7 个格点正好可以容纳两端都有密度峰的周期 2 排列。模型为

$$
H=\frac{\Omega}{2}\sum_i\sigma_i^x-\delta\sum_i n_i+
  \sum_{i\textless j}V_{ij}n_i n_j,\qquad
V_{ij}=\Omega\left(\frac{R_b/a}{|i-j|}\right)^6\quad(i\ne j).
$$


先构造一个实对称矩阵 `V`。对角元为零，失谐 $\delta$ 单独传给模型。保留所有原子对，首尾距离为 $6a$。

```julia
using RydbergQMC, Random, LinearAlgebra

N = 7
Ω = 1.0
δ = 2.0 * Ω
Rb_over_a = 1.4
Vnn = Ω * Rb_over_a^6

V = zeros(N, N)
for j in 2:N, i in 1:(j-1)
    V[i,j] = V[j,i] = Vnn / (j-i)^6
end
@show V[1,2] V[1,3] V[1,N]
```

最近邻相互作用 `V[1,2]` 约为 7.529536，次近邻 `V[1,3]` 是它的 1/64。已有相互作用矩阵时，可用自己的 `V` 替换上面生成的矩阵，并设置 `N = size(V, 1)`。自定义几何时跳过下文 `lat_auto` 的两行核对。

```julia
function lattice_from_matrix(V)
    n = size(V, 1)
    @assert size(V) == (n, n) && n >= 2
    @assert issymmetric(V) && all(iszero, diag(V))
    lat = Lattice(n)
    for j in 2:n, i in 1:(j-1)
        iszero(V[i,j]) && continue
        add_bond!(lat, i, j, V[i,j])
    end
    check(lat)
    return lat
end

lat = lattice_from_matrix(V)
@assert lat.M_int == V
@show lat.Nbond
```

`add_bond!` 会同时登记无向键、邻接矩阵和相互作用矩阵，每对原子只加一次。这里应得到 $7\times6/2=21$ 条键。只修改 `lat.M_int` 会使这些记录不一致。

对于等间距开链，可以直接用内置函数。**第二个参数是最近邻相互作用能量 `Vnn`**。下面顺便检查两种写法是否得到相同的矩阵。

```julia
lat_auto = rydberg_chain_obc(N, Vnn)
@assert lat_auto.M_int ≈ lat.M_int

model = SSEModel(lat; Ω=Ω, δ=δ, ϵ=0.01)
@show model.shift
```

`ϵ` 调节 SSE 键权重，`model.shift` 是算符分解引入的能量平移。后面用库函数恢复物理能量。改变 `V`、$\Omega$、$\delta$ 或 `ϵ` 后要重新构造模型。改变 `V` 时也要从新矩阵重建晶格。

## 2. 先跑一条有限温度链

取 $\beta\Omega=2$。每轮 sweep 更新一次算符串和线团簇。丢弃前 4,000 轮，之后每轮记录一次，共保留 16,000 个样本。总轮数为 `warmup + Niter * thin`。例如 `thin=2` 时，每两轮保留一次，样本数不变。

```julia
β = 2.0 / Ω
pT = (M=256, warmup=4_000, Niter=16_000, thin=1)
thermal = finite_temperature_sse(
    model, β, pT, (expansion_order, density);
    rng=Xoshiro(101), cutoff=:error, return_info=true
)

order = thermal.data[:,1]
ET = block_stats(order; blocksize=500,
                 transform=x -> finite_energy(model, β, x))
rhoT = block_stats(thermal.data[:,2]; blocksize=500)
@show thermal.sweeps thermal.peak_count pT.M
@show ET.estimate ET.stderr rhoT.estimate
```

`thermal.data` 每行是一轮保留的样本，第一列是展开阶数，第二列是全链平均激发密度。`finite_energy` 用平均展开阶数计算总内能 $E_\beta=S-\langle n_{\rm op}\rangle/\beta$。`block_stats` 以连续 500 个样本为一块，用删块 jackknife 估计标准误。

这里 `M` 是**展开阶数的上限**。`cutoff=:error` 会在热化后的峰值达到 `0.95 * M` 时抛错。遇到这种情况可把 `M` 增大到 512 再跑。通过这项检查后，仍应比较不同 `M` 的结果。若要降低温度，增大 $\beta$ 并重新检查截断。

## 3. 换成零温投影

零温函数使用**整条投影串的长度** `M=K`，要求是正偶数，中点左右各有 `K÷2` 个算符。本例从 `K=1084` 开始。下式的系数 12 只用于选取本例的初始长度。实际计算应把 `K` 加倍，检查能量、密度和关联是否都稳定。

```julia
K = 2 * ceil(Int, 12 * model.shift / Ω)
p0 = (M=K, warmup=4_000, Niter=16_000, thin=1)
ground = zero_temperature_sse(
    model, p0, (boundary_energy, site_identity_count, density);
    rng=Xoshiro(102)
)

E0 = block_stats(ground[:,1]; blocksize=500)
Ecount = block_stats(ground[:,2]; blocksize=500,
                     transform=m -> projector_energy(model, K, m))
rho0 = block_stats(ground[:,3]; blocksize=500)
@show K E0.estimate E0.stderr Ecount.estimate Ecount.stderr rho0.estimate
```

- `boundary_energy` 在投影串左端测量总能量，可以直接平均。
- `site_identity_count` 记录单点恒等算符数。保留零计数样本，**先求计数均值，再调用 `projector_energy`**。`transform` 会在每次删块时重算这个非线性估计量。
- `density` 在投影串中点测量全链平均激发密度。下一节改为逐格点测量。

这两种能量估计来自同一条链，有限 `K` 下期望值也可略有差异。小系统可以直接用项目内置的稠密 ED 核对两个温度下的总能量。

```julia
if N <= 12
    @show exact_energy(lat, Ω, δ; β=β)
    @show exact_energy(lat, Ω, δ)
end
```

## 4. 测量格点占据与关联

设 $x_i$ 为当前时间片上第 $i$ 个原子的占据数，取 0 或 1。我们要计算

$$
Q_{ij}=\langle x_i x_j\rangle,\qquad
\rho_i=Q_{ii}=\langle n_i\rangle,\qquad
C_{ij}=Q_{ij}-\rho_i\rho_j.
$$

### 一次测量所有格点

如果只跑一条链，可参考[测量专题](observations_cn.md#connected)，其中用同步删块估计连通关联的误差。本文第 6 节介绍有多条独立链时的做法。

`occupation_observables(c)` 对每个保留样本只读取一次占据态。有限温度取起始时间片，零温取投影串中点。返回的命名元组包含全链平均密度 `n`、占据向量 `n_i` 和未连通的占据乘积矩阵 `n_in_j`。使用 `output=:stats` 在线统计，无需保存全部 `Niter` 张矩阵。

```julia
obs = zero_temperature_sse(model, p0, occupation_observables;
                           rng=Xoshiro(103), output=:stats, blocksize=500)
ρ = obs.mean.n_i
C = obs.mean.n_in_j .- ρ * ρ'
@show obs.nblocks obs.used obs.discarded
@show obs.mean.n ρ C[1,2]
@show obs.std.n_i[1] obs.stderr.n_i[1] obs.tau_int.n_i[1] obs.ess.n_i[1]
@assert diag(obs.mean.n_in_j) ≈ ρ
```

`std` 描述单次观测值的离散程度，`stderr` 用块均值估计平均值的标准误。`tau_int` 是以保留样本间隔为单位的积分自相关时间，`ess` 是有效样本数。每个字段都保持单次观测的结构。

在 Julia 1.13.0 上用上面的种子，第 1 个格点的激发概率约为 0.9381，单次观测的标准差约为 0.241，均值的标准误约为 0.00383。16,000 个相关样本在这个格点上对应约 3,964 个有效样本。

`obs.stderr.n_in_j[1,2]` 给出 $Q_{12}$ 的标准误。估计 $C_{12}$ 的误差还需要考虑与密度的协方差，第 6 节每次删去一整条链，同时重算密度和占据乘积的均值。

### 自选观测量并保留原始样本

只测一种量时，可直接传入 `n`（等价于 `density`）、`n_i` 或 `n_in_j`。只测一个格点或一对格点时，用 `c -> n_i(c, 1)` 或 `c -> n_in_j(c, 1, 2)`。单个回调可以返回实标量、向量、矩阵或由它们组成的嵌套命名元组。像第 2、3 节那样传入**多个函数组成的元组或向量**时，每个函数仍须返回标量。

```julia
selected = finite_temperature_sse(
    model, β, pT, c -> (sites=n_i(c), pair=n_in_j(c, 1, 2));
    rng=Xoshiro(104), cutoff=:error, output=:both, blocksize=500, return_info=true
)
@show size(selected.data.samples.sites) selected.data.samples.pair[1]
@show selected.data.stats.mean.sites selected.data.stats.stderr.pair
```

默认的 `output=:samples` 保存 `Float64` 原始样本，第一维为样本编号。`n`、`n_i` 和 `n_in_j` 对应的尺寸分别为 `(Niter,)`、`(Niter, N)` 和 `(Niter, N, N)`。命名元组保留原字段名。`output=:both` 同时返回 `samples` 和 `stats`。使用 `return_info=true` 时，两者都放在 `.data` 下。

两种需要统计的模式默认取 `blocksize=isqrt(params.Niter)`。块长应为正整数，且至少能分出两个完整块。只有完整块参与统计，原始样本仍保留末尾不足一块的部分。这里 `blocksize=500` 正好分成 32 个完整块。

### 在同一条链上测量能量和占据

```julia
function one_chain(model, params, seed; β=Inf, blocksize=500)
    rng = Xoshiro(seed)
    if β == Inf
        r = zero_temperature_sse(
            model, params, c -> (energy=boundary_energy(c), occ=occupation_observables(c));
            rng, output=:stats, blocksize
        )
        E = r.mean.energy
    else
        r = finite_temperature_sse(
            model, β, params, c -> (order=expansion_order(c), occ=occupation_observables(c));
            rng, cutoff=:error, output=:stats, blocksize
        )
        E = finite_energy(model, β, r.mean.order)
    end
    return (; seed, E, rho=r.mean.occ.n_i, Q=r.mean.occ.n_in_j)
end
```

这里用 `β=Inf` 选择 `zero_temperature_sse`。热化结束后，回调按 `thin` 指定的间隔只读访问组态 `c`。将 `occupation_observables(c)` 嵌套在 `occ` 字段中，就能把同一次测量得到的能量信息和占据放在一起。

## 5. 用多线程跑独立链

同一条链的下一轮依赖上一轮的状态。这里把**独立的马尔可夫链**分配给不同线程，每条链自己热化。用链编号决定随机种子，线程调度顺序不会改变种子。

```julia
function run_chains(model, params; β=Inf, nchains=8, seed=10_000)
    results = Vector{NamedTuple}(undef, nchains)
    Threads.@threads for r in 1:nchains
        results[r] = one_chain(model, params, seed + r; β=β)
    end
    return results
end

@show Threads.nthreads()
chainsT = run_chains(model, pT; β=β, nchains=8, seed=10_000)
chains0 = run_chains(model, p0;      nchains=8, seed=20_000)
@show [r.E for r in chains0]
```

`--threads=4` 在启动 Julia 时设置工作线程数。`nchains=8` 决定独立链数，两者可以不同。这里每种温度各保留 $8\times16\,000=128\,000$ 轮。线程共享只读的 `model` 和参数，每条链独占随机数生成器、采样器、在线统计量和输出位置 `results[r]`。不要对共享数组并发调用 `push!`，也不要在采样中改动模型表。

## 6. 合并结果与估计误差

每条链参与统计的样本数相同，所以可以对各链等权平均。**先合并一阶、二阶矩，再计算连通关联**。对 $C_{ij}$ 的误差，每次删去一整条链，重算密度和乘积。这样保留了同一轮中各观测量之间的相关性。

```julia
function observables(rho, Q)
    return (; rho, C=Q - rho * rho')
end

# xs 中每个元素都是删去一条链后重算出的向量或矩阵
function jackknife_se(xs)
    R = length(xs)
    center = sum(xs) / R
    return sqrt.(((R-1) / R) .* sum(abs2.(x .- center) for x in xs))
end

function summarize(chains)
    R = length(chains)
    @assert R >= 2
    energies = block_stats([r.E for r in chains]; blocksize=1)
    total_rho = sum(r.rho for r in chains)
    total_Q = sum(r.Q for r in chains)
    full = observables(total_rho / R, total_Q / R)
    loo = [observables((total_rho - r.rho) / (R-1),
                       (total_Q - r.Q) / (R-1)) for r in chains]
    return (E=energies.estimate, E_se=energies.stderr,
            rho=full.rho, rho_se=jackknife_se([x.rho for x in loo]),
            C=full.C, C_se=jackknife_se([x.C for x in loo]))
end

resultT = summarize(chainsT)
result0 = summarize(chains0)
for (label, result) in (("finite T", resultT), ("ground state", result0))
    println(label, "   E = ", result.E, " ± ", result.E_se)
    println("i   <n_i>   SE")
    for i in 1:N
        println(i, "   ", round(result.rho[i]; digits=6),
                "   ", round(result.rho_se[i]; digits=6))
    end
    println("C[1,2] = ", result.C[1,2], " ± ", result.C_se[1,2])
    @assert issymmetric(result.C)
    @assert diag(result.C) ≈ result.rho .* (1 .- result.rho)
end
```

`result0.rho[i]` 是零温下第 `i` 个原子的激发概率，`result0.C[i,j]` 是格点 `i,j` 的连通关联。用 `display(result0.C)` 查看整张矩阵。`resultT` 的字段相同。所有能量都是全链总能量，求每原子能量时将估计值和标准误都除以 `N`。

## 7. 如何判断算得是否合理

在 Julia 1.13.0 上用上面的固定种子运行，8 条链合并后的结果如下。误差列是一个链间标准误，单链演示使用另外的种子。不同 Julia 版本的随机序列可能不同。

| 模拟方式 | QMC 总能量 | 标准误 | ED 总能量 |
|---|---:|---:|---:|
| 有限温度，$\beta\Omega=2$ | −7.81548 | 0.04348 | −7.86930 |
| 零温投影，$K=1084$ | −8.25121 | 0.01943 | −8.22376 |

这两项总能量与 ED 的差异都在两倍标准误以内。单链有限温度示例中 `thermal.peak_count` 为 148，低于截断上限 256。

- **检查周期。** 零温下应在第 1、3、5、7 个格点看到明显的密度峰。上面的程序保留了各格点的原始估计，没有强制左右对称。镜像格点的差异可帮助发现采样问题。
- **检查并行。** 只把开头的 `--threads=4` 改成 `--threads=1`，保持链数、种子和软件版本一致。比较各链的能量以及合并后的结果。
- **检查收敛。** 增加热化长度并尝试不同初态。有限温增大 `M`，零温增大 `K`。单链可将 `blocksize` 改为 250、500、1000 比较标准误。多链的标准误只反映链间波动，所有链共同受到的截断或投影偏差需要另行检查。
- **切换到周期 3。** 在第 1 节把 `Rb_over_a` 改为 `2.2`，`δ` 改为 `2.5 * Ω`，在第 2 节把 `pT` 中的 `M` 改为 `2048`，然后从头运行。相互作用增强后，原来的上限 256 已经不够。本例实测有限温单链峰值为 1538，零温 `K` 随 `model.shift` 增至 16568，密度峰移到第 1、4、7 个格点。换参数后仍要检查截断和投影收敛，尤其要留意较弱的关联。

更多推导见[中文手册](guide.zh-CN.md)，各参数的含义见[函数参考](functions_cn.md)，更多测量示例见[观测量脚本](../examples/observations.jl)。如需保存单链计数或绘制累计能量曲线，可参考[有限温度脚本](../examples/finiteT_example.jl)和[零温脚本](../examples/zeroT_example.jl)。
