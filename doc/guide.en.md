# RydbergQMC.jl · Simulation guide

[中文手册](guide.zh-CN.md) · [Project home](../README.md) · [Four-chain results](validation.txt)

Use **finite-temperature SSE** for an equilibrium trace at a specified inverse temperature β. Use **projector SSE** for a ground-state calculation and increase the total projector length until the observable stabilizes. Successive samples in either method can be correlated. Energies in this guide are totals. Divide by the site count L for energy per atom.

## 1. Run and verify

From the repository root, use Julia 1.10 or later. The validation runs below used Julia 1.13.0 on macOS ARM64. The project uses the standard libraries Random, LinearAlgebra and SparseArrays. The chart example also uses the Printf standard library. No extra plotting packages are needed.

```sh
julia --project=. test/runtests.jl
julia --project=. examples/finiteT_example.jl --plot --csv
julia --project=. examples/zeroT_example.jl --plot --csv
julia --project=. examples/square.jl
julia --project=. examples/observations.jl --csv --plot
```

The first command runs the test suite directly. Julia's package test command is `julia --project=. -e 'using Pkg; Pkg.test()'`. For the `finiteT` and `zeroT` scripts, `--plot` writes an SVG and `--csv` writes the sample index, count, running energy and ED level. The files are named `finiteT` and `zeroT` in `results/`. Repeating a command with the same flags replaces those example outputs. The square example prints a projection-length sweep. The [observations example](observations_en.md) writes two CSV tables and an SVG to `results/observations/`.

## 2. Model and geometry

In the occupation basis the Hamiltonian is

$$
H=\frac{\Omega}{2}\sum_i\sigma_i^x-\delta\sum_i n_i+
  \sum_{i\textless j} V_{ij}n_i n_j,\qquad n_i\in\{0,1\}.
$$

The ED matrix uses the positive transverse term. SSE performs the sign rotation of Eq. (13) in [Merali et al., arXiv:2107.00766v3](https://arxiv.org/abs/2107.00766v3). It leaves the spectrum and occupations invariant. An observable involving transverse components must be rotated consistently. Set the lattice spacing to one and use a common energy unit for Ω, δ and V. β has reciprocal energy units.

| Constructor | Meaning |
|---|---|
| `rydberg_chain_obc(L, V)` | Open chain with all pair strengths V/r⁶ |
| `rydberg_square_obc(nx, ny, V)` | Open rectangular array, site index x + (y−1)nx starting from one |
| `lat = Lattice(L)`, then `add_bond!(lat, i, j, v)` | One undirected pair per call. Omitted couplings are zero. Duplicate and self bonds are rejected |
| `SSEModel(lat; Ω, δ, ϵ=0.01)` | Snapshot of couplings, constant shift, bond weights and alias table. Rebuild after changing the lattice |
| `Hamiltonian(lat, Ω, δ)` | Dense matrix with site 1 as the most significant bit |
| `exact_energy(lat, Ω, δ; β=Inf)` | Total ground-state energy or finite-β internal energy, restricted to L ≤ 12 |

SSE requires L ≥ 2 for the pair decomposition, finite δ, Ω ≥ 0 and ϵ ≥ 0. Thermal runs need 0 < β < ∞. The projector needs Ω > 0. A classical Ω=0 model is supported in thermal mode. Very small Ω or nearly forbidden configurations can mix slowly.

## 3. Finite-temperature run

Start Julia with `julia --project=.` in the project directory. This example measures the expansion order and excitation density on the same chain.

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

The time direction is periodic. M is a maximum expansion order. The expansion order $n_{\rm op}$ counts every non-padding operator. The package returns the physical energy after restoring the shift S from the operator decomposition, $E_\beta=S-\langle n_{\rm op}\rangle/\beta$. The thermal density uses the initial state, a valid equal-time slice of the trace.

A peak order at or above 95% of M after warmup triggers the default warning. Use `cutoff=:error` to reject a run or `:ignore` for deliberate truncation tests. This heuristic does not bound the truncation error. Repeat at larger M to verify convergence. A larger M does not lower the temperature.

## 4. Projector run and energy conventions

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

**K is the full even length passed as M.** It corresponds to 2M in the paper. Each side of the midpoint has K/2 factors. The ends have equal trial amplitudes in the sign-rotated basis. The optional initial occupation only starts a chain. It does not fix a trial state. Measure diagonal observables at the midpoint. The supplied `density` uses that slice.

Let $a=LΩ/2$, $S=a+\sum_{i<j} C_{ij}$, $A=SI-U^\dagger H U$ and $Z_k=\langle +|A^k|+\rangle$, where $|+\rangle$ is the product of equal superpositions. Two estimators are available.

| Observable | Ensemble expectation |
|---|---|
| Count m of actual site identity operators | $\langle m\rangle_K=Ka Z_{K-1}/Z_K$. Applying `projector_energy` to the mean targets $S-Z_K/Z_{K-1}$ |
| `boundary_energy(c)` | The left-edge row sum of the rotated Hamiltonian, $-a-δ\sum_i n_i+\sum_{i<j}V_{ij}n_in_j$. Its average gives $S-Z_{K+1}/Z_K$, the midpoint Rayleigh quotient |

The first identity follows by marking and deleting one site identity. A string of length K−1 permits K insertion positions, each with summed weight a. The change of variable q=m+1 in Eqs. (23)–(24) changes the weight distribution. Adding one to every count under the original K-step measure biases the result. Retain m=0 samples, take a mean and transform it once. A zero mean, including in a jackknife replicate, cannot be inverted. Collect more samples or use the edge estimator.

The two energy estimates can differ at finite K. For a 2×2 square with V=1.2, Ω=1.5, δ=−0.65, ϵ=0.05 and K=4, independent matrices give count energy −1.17177, edge energy −1.28987 and ground energy −1.71109. The [square example](../examples/square.jl) increases K to 16 and 64.

## 5. Sampling, callbacks and statistics

| Option | Semantics |
|---|---|
| `M`, `Niter` | Positive integers. Niter counts measurements after warmup and thinning |
| `warmup=0`, `thin=1` | Total sweeps = warmup + Niter × thin. The first retained sample follows warmup + thin sweeps |
| `rng`, `initial` | Pass a separate RNG for each chain. The default initial state is random. Supply a length-L Boolean vector to choose one |
| `return_info=true` | Return data, warmup, thin, sweeps, peak_count and near_cutoff. The cutoff flag applies only to thermal runs |
| `check_every=k` | Check every k sweeps, including warmup. Zero disables checks |
| `copy_cell=true` | Copy the operator string and initial state once per retained row. The read-only model stays shared |

The [`observe` tutorial](observations_en.md) compares all three output modes on a seven-site chain, then checks block size and projection bias and exports the results.

### Choose a callback

Both SSE samplers call `observe(c)` once per retained sample. Treat the live cell and model as read-only. Keep `copy(c)` if you need a snapshot. All callbacks for a given sample see the same cell.

| Single callback | One measurement | Shape with `output=:samples` |
|---|---|---|
| `n` or `density` | Spatial mean of the occupations | `(Niter,)` |
| `n_i` | Occupation of every site | `(Niter, L)` |
| `c -> n_i(c, i)` | Occupation of site `i` | `(Niter,)` |
| `n_in_j` | Products for all pairs, including the diagonal | `(Niter, L, L)` |
| `c -> n_in_j(c, i, j)` | Product for one pair | `(Niter,)` |
| `occupation_observables` | Spatial mean, site vector and product matrix from one state | Named tuple with fields `n`, `n_i`, `n_in_j` of the shapes above |

Sites are numbered from 1. `n(c)` is the spatial mean occupation. The legacy field `c.n` is an operator count. The built-in occupation functions use the initial slice of the thermal trace or the midpoint of the projector. For a different slice, call `state_at(c, p)` after `p` operators, where `0 ≤ p ≤ c.M`. Reuse a length-`L` Boolean buffer with `state_at!(buf, c, p)` for repeated measurements.

In a direct call to `occupation_observables(c)`, the Boolean matrix `n_in_j` reads its entries from the vector `n_i` on demand. Treat both fields as read-only.

One callback can return a `Real`, a real vector or matrix, or a nested `NamedTuple` of these. Keep field names, order and dimensions fixed. Statistics require finite values. For example, `c -> (energy=boundary_energy(c), sites=n_i(c))` measures a scalar and a vector together in projector mode. Passing a tuple or vector **of `k` callbacks** instead requires each function to return a scalar and gives `Niter × k` samples.

### Choose the result

- `output=:samples` (default) returns all `Niter` observations as `Float64` arrays with the sample axis first. Named tuples preserve the field names.
- `output=:stats` accumulates statistics online. Each of `mean`, `std`, `stderr`, `tau_int` and `ess` follows the structure and dimensions of one observation. For multiple scalar callbacks each field is a length-`k` vector.
- `output=:both` returns `(; samples, stats)`. With `return_info=true` the sampler places the selected result under `.data`, for example `result.data.stats.mean`.

The keyword `blocksize` only affects statistics. Its default is `isqrt(params.Niter)`. For a positive block length `b`, at least two full blocks are required. The statistics use the first `b * (params.Niter ÷ b)` observations. A partial final block stays in the raw samples. The statistics also report `blocksize`, `nblocks`, `used` and `discarded`. Keeping all `n_in_j` samples takes `8 * params.Niter * L^2` bytes for the array elements alone. Use `:stats` when the full trace is unnecessary.

For a 2×2 square, first measure the probability that sites 1 and 4 are both excited. Then measure all sites and pairs to form the connected correlation matrix.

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

`r.mean.n_in_j` estimates the unconnected moment $\langle n_i n_j\rangle$. Its diagonal equals `r.mean.n_i` because the occupations are binary. `r.stderr.n_in_j` describes that moment alone. To estimate the uncertainty in `C`, recompute both moments and their difference in every jackknife replicate. The [1D tutorial](example_en.md) leaves out one independent chain at a time. The [measurement script](../examples/observations.jl) leaves out one block at a time from a single chain. See the [function reference](functions_en.md) for all arguments.

For manual stepping, create `s = thermal_sampler(m, β, M; rng)` or `s = projector_sampler(m, K; rng)`. Each `sweep!(s)` returns the live cell. Inspect it with `check(s.cell)`. Use a separate sampler and scratch buffer per chain.

### Interpret the statistics

`mean` is the sample mean over complete blocks. `std` is the sample standard deviation of individual observations, using divisor `used - 1`. `stderr` is the standard deviation of the block means divided by the square root of the number of blocks. Compare several block lengths and retain enough blocks for a stable error estimate.

Use `block_stats(samples; blocksize, transform)` on a saved scalar trace to analyze another block length or a nonlinear transformation. `estimate` is the transform of the mean. `stderr` comes from a delete-one-block jackknife that repeats the transform in every replicate. `std`, `tau_int` and `ess` refer to the untransformed samples. The default block length is `isqrt(length(samples))`. The same complete-block rule applies. Check `used` and `discarded` for the numbers of included and omitted observations.

For raw data, $\tau_{int}\approx b\,\mathrm{var}(\bar x_b)/(2\,\mathrm{var}(x))$ in retained-sample intervals, and $ESS=N_{used}/(2\tau_{int})$. Independent samples have τ near 0.5. Negative correlation can give an ESS greater than the trace length. Constant traces have undefined diagnostics. Use `autocorrelation(x, maxlag)` for lags 0 through maxlag. Check independent starts and stability with longer warmup before trusting a small error.

## 6. Implementation and migration

The operator decomposition in Eqs. (14)–(19) uses d=δ/(L−1) over **all** unordered pairs, including absent couplings. The four bond weights in 00, 01, 10, 11 order are $C,C+d,C+d,C+2d-V$, with $C=|\min(0,d,2d-V)|+ϵ|\min(d,2d-V)|$. The identity and spin-flip site vertices both weigh Ω/2.

- `Model.jl` caches weights, log weights and a Walker–Vose alias table. A proposal draw takes constant time. After 32 rejected projector proposals the code samples the same conditional distribution by a direct scan. This fallback costs O(L²).
- `Cell.jl` stores the initial state plus typed events. `Updates.jl` builds an ordered list per site and visits only adjacent bonds. The string and its working buffers scale as O(M+L), alongside O(L²) pair tables. The typical sweep costs O(M+L) for bounded rejection rates.
- Thermal insertion and removal probabilities both carry a 7/8 factor to prevent deterministic alternating strings at special proposal masses. Each line segment independently proposes with probability 1/2. For a proposed segment the Metropolis log ratio sums log(new)−log(old) over exactly the affected bonds. These symmetric holds preserve local balance. Periodic segments wrap once. Open segments terminate at the edges.
- `Sampling.jl` shares one driver across both modes. `Analysis.jl` provides blocking and lag correlations. ED uses one contribution per unordered pair.

The original `finite_temperature_sse(lat, model_params, sampling_params, observe)` and the corresponding `zero_temperature_sse` still work. Both old include files load the same module. `c.n` retains its two meanings. Prefer the named count accessors. Use `c.ops[p].kind` with `Padding`, `Site`, `Flip`, `Bond`. Legacy `c[p]` and `c.slices` materialize snapshots and can be costly. Editing snapshots has no effect on the chain. Direct construction of the former mutable CellSlice and internal update signatures has changed. Recompute quantitative data produced with the old update and ED routines.

## 7. Validation and throughput

```sh
julia --project=. benchmark/validate.jl
julia --project=. benchmark/benchmarks.jl 1000 5
```

The 11-site chain has V=15.625. Each of four independent chains used 8,000 warmup and 72,000 retained sweeps, seeds 114514, 71, 109, 523, and random, empty and two staggered starts. Errors here are standard errors across the four chain estimates. [Raw output](validation.txt) includes block sizes 500, 1000 and 2000.

| Run | Parameters | QMC total energy | ED |
|---|---|---:|---:|
| Thermal | Ω=V/1.2⁶, δ=3Ω, ϵ=0.01, β=0.7, M=300 | −97.75164 ± 0.05052 | −97.76297 |
| Projector count | Ω=V/1.4⁶, δ=2Ω, ϵ=0.001, K=1400 | −25.50796 ± 0.02783 | −25.51170 |

These traces show seed 114514 alone, with ED dashed. A running mean cannot establish convergence on its own.

![Thermal energy by retained sample](figures/finiteT.svg)

![Projector energy by retained sample](figures/zeroT.svg)

Single-thread benchmark on the same host, count callback only, median of five 1,000-sweep runs after compilation. The timed calls include model setup and the output vector. Bytes refer to cumulative allocations per run.

| Implementation | Thermal μs/sweep | Projector μs/sweep | Thermal bytes | Projector bytes |
|---|---:|---:|---:|---:|
| Initial local bug fixes before the refactor | 165.176 | 810.129 | 263,695,040 | 1,205,238,192 |
| Refactored package | 4.106 | 20.252 | 55,472 | 162,816 |

This measures throughput. Effective samples per second also depend on the observable and autocorrelation. Validate the target geometry and parameters independently. The regression suite checks independent small-system matrices, two-site pure drive, an interacting chain, a negative-detuning square, periodic and open segments, the zero-drive thermal limit, API behavior and diagnostics.
