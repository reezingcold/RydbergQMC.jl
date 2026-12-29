# RydbergQMC.jl function reference

[中文](functions_cn.md) · [Runnable examples](#quickstart) · [Chain tutorial](example_en.md) · [Measurement tutorial](observations_en.md) · [S₂ guide](entropy_en.md) · [Project home](../README.md)

Start with [`SSEModel`](#api-ssemodel). Use [thermal SSE](#api-finite-temperature-sse) or [ground-state projection](#api-zero-temperature-sse) for energy, [`occupation_observables`](#api-occupation-observables) for local occupations and [`renyi2_entropy`](#renyi) for entropy. The four-site examples below walk through these calculations.

<a id="index"></a>

## Contents

| Public interface | Function or type |
| --- | --- |
| [Lattices and interactions](#lat) | [`rydberg_chain_obc`](#api-rydberg-chain-obc) · [`rydberg_square_obc`](#api-rydberg-square-obc) · [`Lattice`](#api-lattice) · [`add_bond!`](#api-add-bond-mut) · [`check` · Lattice](#api-check-lattice) · [`adjacent_sites`](#api-adjacent-sites) · [`uniform_sample_bond`](#api-uniform-sample-bond) |
| [Model and weights](#model) | [`SSEModel`](#api-ssemodel) · [`construct_Cmat`](#api-construct-cmat) · [`construct_Wbond`](#api-construct-wbond) |
| [Running a Monte Carlo chain](#sample) | [`finite_temperature_sse`](#api-finite-temperature-sse) · [`zero_temperature_sse`](#api-zero-temperature-sse) |
| [Stepping a sampler](#step) | [`thermal_sampler`](#api-thermal-sampler) · [`projector_sampler`](#api-projector-sampler) · [`sweep!`](#api-sweep-mut) |
| [Configurations and observables](#obs) | [`occupation_observables`](#api-occupation-observables) · [`n`](#api-n) · [`n_i`](#api-n-i) · [`n_in_j`](#api-n-in-j) · [`density`](#api-density) · [`state_at`](#api-state-at) · [`state_at!`](#api-state-at-mut) · [`expansion_order`](#api-expansion-order) · [`site_identity_count`](#api-site-identity-count) · [`boundary_energy`](#api-boundary-energy) · [`check` · Cell](#api-check-cell) |
| [Energy from operator counts](#energy) | [`finite_energy`](#api-finite-energy) · [`projector_energy`](#api-projector-energy) |
| [Uncertainty and autocorrelation](#stats) | [`block_stats`](#api-block-stats) · [`autocorrelation`](#api-autocorrelation) |
| [Exact diagonalization](#ed) | [`Hamiltonian`](#api-hamiltonian) · [`exact_energy`](#api-exact-energy) |
| [Second Rényi entropy](#renyi) | [`renyi2_entropy` · model](#api-renyi2-entropy-model) · [`renyi2_entropy` · saved endpoints](#api-renyi2-entropy-saved-endpoints) |
| [Public types and fields](#types) | [`OperatorKind`](#kinds) · [`Lattice`](#fields-lattice) · [`SSEModel`](#fields-ssemodel) · [`Operator`](#fields-operator) · [`Cell`](#fields-cell) · [`CellSlice`](#fields-cellslice) |
| [Indexing, copying and display](#base) | [`Base.length`](#api-base-length) · [`Base.firstindex`](#api-base-firstindex) · [`Base.lastindex`](#api-base-lastindex) · [`Base.getindex`](#api-base-getindex) · [`Base.copy`](#api-base-copy) · [`Base.getproperty` · Cell](#api-base-getproperty-cell) · [`Base.getproperty` · CellSlice](#api-base-getproperty-cellslice) · [`Base.propertynames` · Cell](#api-base-propertynames-cell) · [`Base.propertynames` · CellSlice](#api-base-propertynames-cellslice) · [`Base.show`](#api-base-show) |

**Implementation details**<br>
[Sampler storage and internal types](#storage) · [Weights and alias sampling](#weights) · [Reconstructing time slices](#slices) · [Diagonal and world-line updates](#update) · [Chain, measurement and validation helpers](#loop) · [Entropy dispatch and results](#wrapper) · [Fixed-region SWAP and ratios](#swap) · [Dynamic SWAP regions](#dynamic) · [Projector endpoints and four-chain contractions](#endpoint) · [Equilibrium increments and reweighting](#equilibrium)

**Script appendices**<br>
[Example scripts](#examples) · [Benchmark and validation scripts](#bench)

This reference covers 175 named function and method definitions and 18 structs in `src/`, plus 26 functions in `examples/` and `benchmark/`. Overloads share parameter descriptions and link to individual definitions. A trailing `!` usually indicates mutation. In signatures, parameters after `;` are keywords. Julia infers type parameters such as `F` in `where F`.

## Notation and counting conventions

| Symbol | Meaning in the code |
| --- | --- |
| `L`, `N` | Number of sites. Indices start at 1. Occupation `true` denotes an excitation and `false` the local ground state. |
| `Ω`, `δ`, `V` | Rabi frequency, detuning and interaction strength in common energy units with ℏ = 1. Inverse temperature `β` makes `βΩ` dimensionless. |
| `ϵ`, `S` | `ϵ` sets an extra shift in diagonal bond weights and defaults to 0.01. `S = model.shift` is the constant restored in the energy estimators. |
| `M` | Thermal SSE uses the capacity including padding. Zero-temperature SSE uses the full even string length, with `M÷2` operators on each side of the midpoint. |
| `K` | For `projector_energy` pass the full `M` as `K`. For `renyi2_entropy`, `K` is the power applied to the ket, also the length of one arm or one free endpoint string. Use `M = 2K` to match the midpoint projection power. |
| `p` | `state_at(c,p)` returns occupations after `p` operators for `p in 0:M`. The slice `c[p]` describes operator `p` for `p in 1:M`. |

<a id="quickstart"></a>

## A four-site chain

Run `julia --project=. -t 4` in the project root. Execute this setup, then choose any example. These short runs illustrate the interface. For production estimates, check convergence in string length, warmup and sample count, and compare errors across block sizes.

```julia
using RydbergQMC, Random
lat = rydberg_chain_obc(4, 1.2^6)
model = SSEModel(lat; Ω=1.0, δ=1.5, ϵ=0.01)
@assert check(lat) == "all proper"
```

### Thermal energy

Column 1 contains expansion orders and column 2 contains mean excitation densities. `block_stats` applies the energy formula to the overall mean and each leave-one-block-out mean. `exact_energy` gives the total energy at the same inverse temperature.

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

### Two ground-state energy estimators

Column 1 counts `Site` operators. The estimator uses the reciprocal of the mean. Averaging per-sample reciprocals changes the result. Column 2 records the local energy at the boundary. The estimators may differ at finite projection lengths and should approach the same ground-state energy as the projection grows.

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

### Local occupations and connected correlations

`occupation_observables` reads the midpoint once per row. `:stats` accumulates component means and variances without storing the matrix trace. `stderr.n_in_j` applies to the pair product. See the [complete script](../examples/observations.jl) for synchronized block omissions when estimating connected errors.

```julia
r0 = zero_temperature_sse(model, (M=192, warmup=500, Niter=4000),
                          occupation_observables; rng=Xoshiro(19),
                          output=:stats, blocksize=100)
rho = r0.mean.n_i
C = r0.mean.n_in_j .- rho * rho'
@show rho C[1, 3] r0.std.n_i[1] r0.stderr.n_i[1] r0.tau_int.n_i[1]
@assert C[1, 1] ≈ rho[1] * (1 - rho[1])
```

### Estimate S₂ from a model

With `profile=true` the result includes the empty set, `[1]` and `[1,2]`. The diagnostic `trips` records round trips between the shortest and longest regions for each chain.

```julia
r = renyi2_entropy(model; K=96, A=[1, 2], method=:dynamic,
                   runs=6, warmup=500, keep=4000, seed=20, profile=true)
@assert r.curve[1].status == :exact && r.curve[3].l == 2
@show r.S2 r.stderr r.status r.diagnostics.trips
```

### Check the endpoint interface with known amplitudes

Six identical synthetic frequency tables represent equal amplitudes for `00` and `11`. One-site purity is 1/2, so `S₂ = ln 2`. This checks the data format and contraction. Use independently sampled chains to estimate statistical uncertainty.

```julia
chains = [[Bool[0, 0], Bool[1, 1]] for _ in 1:6]
bell = renyi2_entropy(chains, 2; A=[1], seed=21)
@assert bell.S2 ≈ log(2)
```

<a id="lat"></a>

## 01 · Lattices and interactions

[↑ Contents](#index) · [中文](functions_cn.md#lat)

[`rydberg_chain_obc`](#api-rydberg-chain-obc) · [`rydberg_square_obc`](#api-rydberg-square-obc) · [`Lattice`](#api-lattice) · [`add_bond!`](#api-add-bond-mut) · [`check` · Lattice](#api-check-lattice) · [`adjacent_sites`](#api-adjacent-sites) · [`uniform_sample_bond`](#api-uniform-sample-bond)

For regular open arrays, use either builder below. For a custom geometry, call `Lattice(L)`, then `add_bond!` once for each desired pair. Verify the matrices against the bond list with `check(lat)`.

<a id="api-rydberg-chain-obc"></a>

### `rydberg_chain_obc`

Build an open chain with unit spacing and van der Waals couplings for every pair.

```text
rydberg_chain_obc(L::Integer, V::Real)
```

| Parameter | Meaning |
| --- | --- |
| `L` | Positive number of atoms on the chain. |
| `V` | Nearest-neighbor interaction energy, finite after conversion to `Float64`. For a blockade radius `Rb` and spacing `a`, use `Ω*(Rb/a)^6`. |

**Return value and side effects**<br>
Returns a `Lattice` with coupling `V/(j-i)^6` for `i<j`. The two ends use their full separation.

[`src/Lattice.jl · L72`](../src/Lattice.jl#L72) · [中文](functions_cn.md#api-rydberg-chain-obc) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-rydberg-square-obc"></a>

### `rydberg_square_obc`

Build an open rectangular array with equal horizontal and vertical lattice spacings.

```text
rydberg_square_obc(Lx::Integer, Ly::Integer, V::Real)
```

| Parameter | Meaning |
| --- | --- |
| `Lx` | Positive number of sites along x. |
| `Ly` | Positive number of sites along y. The x index varies fastest in `i=x+(y-1)*Lx`. |
| `V` | Nearest-neighbor energy, finite after conversion to `Float64`. A pair receives `V/(Δx²+Δy²)^3`. |

**Return value and side effects**<br>
Returns a `Lattice` on `Lx*Ly` sites, including diagonal and more distant pairs.

[`src/Lattice.jl · L87`](../src/Lattice.jl#L87) · [中文](functions_cn.md#api-rydberg-square-obc) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-lattice"></a>

### `Lattice`

Start an empty undirected interaction graph and populate it with `add_bond!`.

```text
Lattice(L::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `L` | Positive number of sites, indexed by `1:L`. |

**Return value and side effects**<br>
Returns a `Lattice` with two zero matrices and an empty edge list. Building an `SSEModel` requires at least two sites.

[`src/Lattice.jl · L16`](../src/Lattice.jl#L16) · [中文](functions_cn.md#api-lattice) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-add-bond-mut"></a>

### `add_bond!`

Register one undirected edge and assign its interaction energy.

```text
add_bond!(lat::Lattice, node1::Integer, node2::Integer, V::Real)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | The `Lattice` to modify. Finish constructing the graph before creating the model. |
| `node1` | First site index in `1:lat.L`. |
| `node2` | Second site index. It must differ from the first. Reversing an existing edge also counts as a duplicate. |
| `V` | Finite real coupling energy. Zero still registers an edge. |

**Return value and side effects**<br>
Updates the adjacency matrix, coupling matrix, pair list and count. Returns the same `lat`.

[`src/Lattice.jl · L29`](../src/Lattice.jl#L29) · [中文](functions_cn.md#api-add-bond-mut) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-check-lattice"></a>

### `check` · Lattice

Verify that the matrices and the edge list describe the same graph.

```text
check(lat::Lattice)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Graph to validate. Checks dimensions, edge count, duplicates, symmetry, diagonal entries and finiteness. |

**Return value and side effects**<br>
Returns `"all proper"` on success and throws on failure. The separate `check(c)` method validates a configuration.

[`src/Lattice.jl · L43`](../src/Lattice.jl#L43) · [中文](functions_cn.md#api-check-lattice) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-adjacent-sites"></a>

### `adjacent_sites`

Find all sites connected to a given site.

```text
adjacent_sites(lat::Lattice, site::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Graph whose registered edges determine adjacency, including zero-strength edges. |
| `site` | Central site index in `1:lat.L`. |

**Return value and side effects**<br>
Returns the indices in increasing order, or an empty vector for an isolated site.

[`src/Lattice.jl · L63`](../src/Lattice.jl#L63) · [中文](functions_cn.md#api-adjacent-sites) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="api-uniform-sample-bond"></a>

### `uniform_sample_bond`

Draw one registered edge uniformly, with probability `1/lat.Nbond` per edge.

```text
uniform_sample_bond(rng::AbstractRNG, lat::Lattice)
uniform_sample_bond(lat::Lattice)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | Optional first positional argument. Defaults to `Random.default_rng()`. |
| `lat` | Graph with at least one registered edge. Couplings do not affect the probabilities. |

**Return value and side effects**<br>
Returns `(i,j)` with `i<j` and advances the RNG.

[`src/Lattice.jl · L65`](../src/Lattice.jl#L65) · [`src/Lattice.jl · L69`](../src/Lattice.jl#L69) · [中文](functions_cn.md#api-uniform-sample-bond) · [↑ Section](#lat) · [↑ Contents](#index)

<a id="model"></a>

## 02 · Model and weights

[↑ Contents](#index) · [中文](functions_cn.md#model)

Build `SSEModel` once to cache all weights. Detuning is distributed over every pair, including pairs with zero coupling. For `i<j`, let `d = δ/(L−1)` and `u = min(d, 2d−Vᵢⱼ)`. Then `Cᵢⱼ = max(0,−u) + ϵ·abs(u)`. Changing `ϵ` affects the sampling weights and total shift while leaving the physical Hamiltonian unchanged.

<a id="api-ssemodel"></a>

### `SSEModel`

Precompute shifts, diagonal weights and the alias table once. Independent chains can share the model.

```text
SSEModel(lat::Lattice; Ω::Real, δ::Real, ϵ::Real=0.01)
SSEModel(lat::Lattice, p::NamedTuple)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Completed `Lattice` with at least two sites. Its couplings are checked and copied. |
| `Ω` | Finite nonnegative Rabi frequency. A site operator has weight `Ω/2`. Projector sampling requires `Ω>0`. |
| `δ` | Finite uniform detuning in the Hamiltonian term `−δ∑ᵢnᵢ`. |
| `ϵ` | Finite nonnegative dimensionless factor, default `0.01`. Adjusts diagonal weights and the constant shift, affecting sampling and finite-power convergence. |
| `p` | Alternative named tuple with required `Ω` and `δ` and optional `ϵ`. Other fields are ignored by this constructor. |

**Return value and side effects**<br>
Returns an `SSEModel`. Treat its arrays as read-only and rebuild after editing the original graph. Use the same model’s `shift` for energy conversion.

[`src/Model.jl · L92`](../src/Model.jl#L92) · [`src/Model.jl · L129`](../src/Model.jl#L129) · [中文](functions_cn.md#api-ssemodel) · [↑ Section](#model) · [↑ Contents](#index)

<a id="api-construct-cmat"></a>

### `construct_Cmat`

Construct the matrix of SSE pair shifts for inspecting the decomposition and for legacy calls.

```text
construct_Cmat(lat::Lattice, δ::Real, ϵ::Real)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Lattice containing the couplings, with at least two sites. |
| `δ` | On-site detuning, divided internally by `L-1`. |
| `ϵ` | Nonnegative regularization factor, required here. |

**Return value and side effects**<br>
Returns an `L × L` matrix with `Cᵢⱼ` in the strict upper triangle `i<j` and zeros elsewhere.

[`src/Model.jl · L58`](../src/Model.jl#L58) · [中文](functions_cn.md#api-construct-cmat) · [↑ Section](#model) · [↑ Contents](#index)

<a id="api-construct-wbond"></a>

### `construct_Wbond`

Construct the weight matrix for each two-site occupation.

```text
construct_Wbond(lat::Lattice, δ::Real, C::AbstractMatrix)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Lattice used to build `C`. |
| `δ` | On-site detuning used for `C`. |
| `C` | `L × L` shift matrix returned by `construct_Cmat`. |

**Return value and side effects**<br>
Returns four matrices in a vector ordered `00,01,10,11`. Read only `i<j`. The entries are `C`, `C+d`, `C+d` and `C+2d−V` with `d=δ/(L−1)`.

[`src/Model.jl · L68`](../src/Model.jl#L68) · [中文](functions_cn.md#api-construct-wbond) · [↑ Section](#model) · [↑ Contents](#index)

<a id="sample"></a>

## 03 · Running a Monte Carlo chain

[↑ Contents](#index) · [中文](functions_cn.md#sample)

Pass `output` and `blocksize` as sampler keywords after the semicolon. The callback result determines the shape of each statistic. Give each independent chain its own random stream and mutable buffers.

| `observe` | Raw samples | `stats.mean` |
| --- | --- | --- |
| `n` | `Niter` | `Float64` |
| `n_i` | `Niter × L` | `L` |
| `n_in_j` | `Niter × L × L` | `L × L` |
| `occupation_observables` | All three fields | `.n`, `.n_i`, `.n_in_j` |
| `(density, c -> n_i(c,1))` | `Niter × 2` | `2` |

`std` is the sample standard deviation with denominator `used−1`. `stderr` is the sample standard deviation of block means divided by `√nblocks`. `tau_int` estimates the integrated autocorrelation time in saved-sample intervals, and `ess` is the effective sample count. Both are `NaN` for constant traces. Vary block size to check error stability.

<a id="api-finite-temperature-sse"></a>

### `finite_temperature_sse`

Create a thermal sampler and run one Markov chain. Use `expansion_order` to measure the number of non-padding operators.

```text
finite_temperature_sse(
    lat::Lattice, p::NamedTuple, params::NamedTuple, observe::F;
    kwargs...) where F
finite_temperature_sse(
    model::SSEModel, β::Real, params::NamedTuple, observe::F;
    rng::AbstractRNG=Random.default_rng(), initial=nothing, kwargs...) where F
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Lattice for the form taking explicit physical parameters. |
| `p` | Named tuple of physical parameters. Supply `β, Ω, δ` and optionally `ϵ=0.01`. |
| `p.β` | Required finite positive inverse temperature. |
| `p.Ω` | Required finite Rabi frequency. Must be nonnegative. |
| `p.δ` | Required finite detuning common to all sites. |
| `p.ϵ` | Optional finite nonnegative regularizer of the diagonal weights, default `0.01`. |
| `model` | A precomputed `SSEModel` for reusing the same weights. |
| `β` | Inverse temperature when passing a model. Must be finite and strictly positive. |
| `params` | Named tuple of sampling settings with the fields below. |
| `params.M` | Required positive operator capacity including padding. Increase `M` when orders approach the cutoff. |
| `params.Niter` | Required positive number of rows retained after warmup and thinning. |
| `params.warmup` | Nonnegative number of initial sweeps to discard, default 0. |
| `params.thin` | Positive number of sweeps per retained row, default 1. Total sweeps are `warmup + thin*Niter`. |
| `observe` | Once per retained row, `f(c)` returns a real scalar, vector, matrix or nested named tuple of these. Keep shapes, field names and field order fixed. A tuple or vector of callbacks requires one scalar per callback. |
| `rng` | RNG, default `Random.default_rng()`. Use a separately seeded `Xoshiro` for each independent run. |
| `initial` | Initial occupations, one per site, convertible to a Boolean vector. The default `nothing` draws random bits. |
| `kwargs` | Forwarded keywords. The lattice form also accepts `rng` and `initial`. Both forms take the following six controls. |
| `output` | `:samples` (default) saves the trace, `:stats` keeps online statistics only, and `:both` returns `(; samples, stats)` for the same chain. |
| `blocksize` | Records per complete block for statistics. `nothing` uses `isqrt(params.Niter)`. Supply a positive integer allowing at least two blocks. Ignored for `:samples`. |
| `copy_cell` | Default `false` borrows the live cell. With `true`, copy mutable state once per recorded row. All its callbacks share that copy. |
| `check_every` | Consistency-check interval in sweeps, including warmup. A nonnegative integer, with 0 disabling checks by default. |
| `cutoff` | If the thermal peak order after warmup reaches `0.95M`, warn with `:warn` (default), throw with `:error` or suppress with `:ignore`. Projector runs never trigger the cutoff. |
| `return_info` | Default `false`. Set to `true` to return data with diagnostics. |

**Return value and side effects**<br>
`:samples` returns `Float64` arrays with `Niter` first. Named tuples store traces by field. Callback collections yield one column per function. `:stats` returns componentwise `mean`, `std`, `stderr`, `tau_int` and `ess` plus `nblocks`, `blocksize`, `used` and `discarded` for the run. Only statistics omit an incomplete tail. With `return_info=true` the chosen result is under `data` alongside `warmup`, `thin`, `sweeps`, `peak_count` and `near_cutoff`. The peak covers all post-warmup sweeps.

[`src/Sampling.jl · L88`](../src/Sampling.jl#L88) · [`src/Sampling.jl · L92`](../src/Sampling.jl#L92) · [中文](functions_cn.md#api-finite-temperature-sse) · [↑ Section](#sample) · [↑ Contents](#index)

<a id="api-zero-temperature-sse"></a>

### `zero_temperature_sse`

Run one projector chain with free ends. Use `occupation_observables` for midpoint density, local occupations and pair products in one callback.

```text
zero_temperature_sse(
    lat::Lattice, p::NamedTuple, params::NamedTuple, observe::F;
    kwargs...) where F
zero_temperature_sse(
    model::SSEModel, params::NamedTuple, observe::F;
    rng::AbstractRNG=Random.default_rng(), initial=nothing, kwargs...) where F
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Lattice for the form taking explicit physical parameters. |
| `p` | Named tuple of physical parameters. Supply `Ω, δ` and optionally `ϵ=0.01`. An extra `β` field is ignored. |
| `p.Ω` | Required finite Rabi frequency. Must be strictly positive. |
| `p.δ` | Required finite detuning common to all sites. |
| `p.ϵ` | Optional finite nonnegative regularizer of the diagonal weights, default `0.01`. |
| `model` | A precomputed `SSEModel` for reusing the same weights. Requires `Ω>0`. |
| `params` | Named tuple of sampling settings with the fields below. |
| `params.M` | Required positive even number of operators on the full string. The midpoint has `M÷2` operators on each side. |
| `params.Niter` | Required positive number of rows retained after warmup and thinning. |
| `params.warmup` | Nonnegative number of initial sweeps to discard, default 0. |
| `params.thin` | Positive number of sweeps per retained row, default 1. Total sweeps are `warmup + thin*Niter`. |
| `observe` | Once per retained row, `f(c)` returns a real scalar, vector, matrix or nested named tuple of these. Keep shapes, field names and field order fixed. A tuple or vector of callbacks requires one scalar per callback. |
| `rng` | RNG, default `Random.default_rng()`. Use a separately seeded `Xoshiro` for each independent run. |
| `initial` | Initial occupations, one per site, convertible to a Boolean vector. The default `nothing` draws random bits. |
| `kwargs` | Forwarded keywords. The lattice form also accepts `rng` and `initial`. Both forms take the following six controls. |
| `output` | `:samples` (default) saves the trace, `:stats` keeps online statistics only, and `:both` returns `(; samples, stats)` for the same chain. |
| `blocksize` | Records per complete block for statistics. `nothing` uses `isqrt(params.Niter)`. Supply a positive integer allowing at least two blocks. Ignored for `:samples`. |
| `copy_cell` | Default `false` borrows the live cell. With `true`, copy mutable state once per recorded row. All its callbacks share that copy. |
| `check_every` | Consistency-check interval in sweeps, including warmup. A nonnegative integer, with 0 disabling checks by default. |
| `cutoff` | If the thermal peak order after warmup reaches `0.95M`, warn with `:warn` (default), throw with `:error` or suppress with `:ignore`. Projector runs never trigger the cutoff. |
| `return_info` | Default `false`. Set to `true` to return data with diagnostics. |

**Return value and side effects**<br>
`:samples` returns `Float64` arrays with `Niter` first. Named tuples store traces by field. Callback collections yield one column per function. `:stats` returns componentwise `mean`, `std`, `stderr`, `tau_int` and `ess` plus `nblocks`, `blocksize`, `used` and `discarded` for the run. Only statistics omit an incomplete tail. With `return_info=true` the chosen result is under `data` alongside `warmup`, `thin`, `sweeps`, `peak_count` and `near_cutoff`. The peak covers all post-warmup sweeps.

[`src/Sampling.jl · L110`](../src/Sampling.jl#L110) · [`src/Sampling.jl · L114`](../src/Sampling.jl#L114) · [中文](functions_cn.md#api-zero-temperature-sse) · [↑ Section](#sample) · [↑ Contents](#index)

<a id="step"></a>

## 04 · Stepping a sampler

[↑ Contents](#index) · [中文](functions_cn.md#step)

Construct a sampler once and call `sweep!` repeatedly. Use `copy(c)` to retain a configuration, or `state_at(c,p)` to retain just the occupations.

<a id="api-thermal-sampler"></a>

### `thermal_sampler`

Create a finite-temperature SSE sampler for manual warmup, sweeps and measurements.

```text
thermal_sampler(
    model::SSEModel, β::Real, M::Integer;
    rng::AbstractRNG=Random.default_rng(), initial=nothing)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. |
| `β` | Positive finite inverse temperature. Its product with the total proposal weight must be finite. |
| `M` | Positive integer expansion cutoff and fixed string length including padding. Increase it if expansion orders approach the cutoff. |
| `rng` | Defaults to `Random.default_rng()`. Supply separately seeded generators for independent parallel chains. |
| `initial` | Initial binary occupations of length `model.L`, copied internally. The default `nothing` gives a random start. |

**Return value and side effects**<br>
Return a `Sampler{Thermal}` before warmup. Each call to `sweep!(s)` advances the chain by one sweep.

[`src/Updates.jl · L22`](../src/Updates.jl#L22) · [中文](functions_cn.md#api-thermal-sampler) · [↑ Section](#step) · [↑ Contents](#index)

<a id="api-projector-sampler"></a>

### `projector_sampler`

Create a zero-temperature SSE projector sampler with free imaginary-time endpoints.

```text
projector_sampler(
    model::SSEModel, M::Integer;
    rng::AbstractRNG=Random.default_rng(), initial=nothing)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel` with `Ω > 0`. |
| `M` | Full length of this projector string. It must be a positive even integer. The midpoint follows operator `M÷2`. |
| `rng` | Defaults to `Random.default_rng()`. Use independent random streams for independent chains. |
| `initial` | The `model.L` initial binary occupations to copy. The default `nothing` gives a random start. Later sweeps can change this state. |

**Return value and side effects**<br>
Return a `Sampler{Projector}` before warmup. Iterate with `sweep!(s)` and increase `M` to check projection convergence.

[`src/Updates.jl · L30`](../src/Updates.jl#L30) · [中文](functions_cn.md#api-projector-sampler) · [↑ Section](#step) · [↑ Contents](#index)

<a id="api-sweep-mut"></a>

### `sweep!`

Advance one full Monte Carlo sweep by updating diagonal positions and then the world-line segments at every site.

```text
sweep!(s::Sampler)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler created by `thermal_sampler` or `projector_sampler`. Use a separate sampler for each independent chain. |

**Return value and side effects**<br>
Update the sampler and return its live `s.cell`. The next sweep reuses that object. Use `copy(sweep!(s))` to retain the result.

[`src/Updates.jl · L204`](../src/Updates.jl#L204) · [中文](functions_cn.md#api-sweep-mut) · [↑ Section](#step) · [↑ Contents](#index)

<a id="obs"></a>

## 05 · Configurations and observables

[↑ Contents](#index) · [中文](functions_cn.md#obs)

[`occupation_observables`](#api-occupation-observables) · [`n`](#api-n) · [`n_i`](#api-n-i) · [`n_in_j`](#api-n-in-j) · [`density`](#api-density) · [`state_at`](#api-state-at) · [`state_at!`](#api-state-at-mut) · [`expansion_order`](#api-expansion-order) · [`site_identity_count`](#api-site-identity-count) · [`boundary_energy`](#api-boundary-energy) · [`check` · Cell](#api-check-cell)

`density(c)` averages over sites. Use `n_i(c,i)` for a single site or `state_at(c,p)[i]` at a chosen slice, with `p=c.M÷2` for the projector midpoint or `p=0` for the thermal boundary.

<a id="api-occupation-observables"></a>

### `occupation_observables`

Read the thermal boundary or projector midpoint once to measure density, site occupations and pair products together.

```text
occupation_observables(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Current thermal or projector cell. A direct call creates an independent occupation snapshot. The sampler reuses a buffer when given this function directly. |

**Return value and side effects**<br>
Return a named tuple with `n`, `n_i` and `n_in_j`. The vector and lazy matrix share one snapshot and should be treated as read-only. For the connected correlation `⟨nᵢnⱼ⟩ − ⟨nᵢ⟩⟨nⱼ⟩`, omit the same block from all three moments to estimate the error as in `examples/observations.jl`.

[`src/Observations.jl · L42`](../src/Observations.jl#L42) · [中文](functions_cn.md#api-occupation-observables) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-n"></a>

### `n`

Compute the spatially averaged excitation density of one configuration, equivalent to `density(c)`.

```text
n(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | A thermal cell supplies `c.initial` and a projector cell supplies the occupations at `c.M÷2`. |

**Return value and side effects**<br>
Return the number of excited sites divided by `c.L`, between zero and one. The separate field `c.n` counts operators.

[`src/Observations.jl · L2`](../src/Observations.jl#L2) · [中文](functions_cn.md#api-n) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-n-i"></a>

### `n_i`

Read the excitation occupations of all sites or one selected site in a single measurement.

```text
n_i(c::Cell)
n_i(c::Cell, i::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Thermal cell measured at its initial boundary or projector cell measured at its midpoint. |
| `i` | Site index in `1:c.L` for the single-site form. |

**Return value and side effects**<br>
A direct call to `n_i(c)` returns an independent `Vector{Bool}` snapshot of length `c.L`. The form `n_i(c,i)` returns one `Bool`. Passing `n_i` directly as a sampling callback enables internal reuse of a temporary vector.

[`src/Observations.jl · L8`](../src/Observations.jl#L8) · [`src/Observations.jl · L9`](../src/Observations.jl#L9) · [中文](functions_cn.md#api-n-i) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-n-in-j"></a>

### `n_in_j`

Measure the equal-time product `nᵢnⱼ` for the full matrix or a selected pair of sites.

```text
n_in_j(c::Cell)
n_in_j(c::Cell, i::Integer, j::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Cell supplying occupations at the thermal boundary or projector midpoint. |
| `i` | First site index in `1:c.L` for the single-pair form. |
| `j` | Second site index in `1:c.L` for the single-pair form. It can equal `i`. |

**Return value and side effects**<br>
A direct call to `n_in_j(c)` returns a read-only lazy Boolean matrix of shape `c.L × c.L` backed by an independent snapshot. The form `n_in_j(c,i,j)` tracks only the two selected occupations and returns one `Bool`. The sample mean estimates the unconnected moment `⟨nᵢnⱼ⟩`.

[`src/Observations.jl · L19`](../src/Observations.jl#L19) · [`src/Observations.jl · L20`](../src/Observations.jl#L20) · [中文](functions_cn.md#api-n-in-j) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-density"></a>

### `density`

Measure the fraction of excited sites in one configuration.

```text
density(c::Cell{Thermal})
density(c::Cell{Projector})
```

| Parameter | Meaning |
| --- | --- |
| `c` | A thermal cell supplies `c.initial`, while a projector cell supplies `state_at(c, c.M÷2)`. |

**Return value and side effects**<br>
Return the excitation count divided by `c.L`, a scalar between zero and one.

[`src/Cell.jl · L67`](../src/Cell.jl#L67) · [`src/Cell.jl · L68`](../src/Cell.jl#L68) · [中文](functions_cn.md#api-density) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-state-at"></a>

### `state_at`

Reconstruct all occupations at a selected position for independent storage.

```text
state_at(c::Cell, p::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Thermal or projector configuration to inspect. |
| `p` | Number of applied operators in `0:c.M`. Choose `0` or `c.M` for the two ends. |

**Return value and side effects**<br>
Return a newly allocated Boolean vector of length `c.L`. Use `state_at!` for repeated measurements.

[`src/Cell.jl · L64`](../src/Cell.jl#L64) · [中文](functions_cn.md#api-state-at) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-state-at-mut"></a>

### `state_at!`

Replay flips among the first `p` operators to reconstruct occupations in a reusable buffer.

```text
state_at!(dst::AbstractVector{Bool}, c::Cell, p::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `dst` | Writable one-based Boolean vector of length `c.L` that must not alias `c.initial`. |
| `c` | Configuration supplying the initial state and operator string. |
| `p` | Number of operators applied, in `0:c.M`. Zero selects the initial state and `c.M÷2` the projector midpoint. |

**Return value and side effects**<br>
Overwrite and return `dst`, leaving the configuration intact. Copy the buffer before reuse if the state must be retained.

[`src/Cell.jl · L49`](../src/Cell.jl#L49) · [中文](functions_cn.md#api-state-at-mut) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-expansion-order"></a>

### `expansion_order`

Measure the current expansion order of a thermal SSE configuration.

```text
expansion_order(c::Cell{Thermal})
```

| Parameter | Meaning |
| --- | --- |
| `c` | Thermal configuration of type `Cell{Thermal}`. |

**Return value and side effects**<br>
Return the non-padding count `c.n`. Average these samples before passing the mean to `finite_energy`.

[`src/Cell.jl · L31`](../src/Cell.jl#L31) · [中文](functions_cn.md#api-expansion-order) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-site-identity-count"></a>

### `site_identity_count`

Count site identity operators in a projector string for the zero-temperature energy estimator.

```text
site_identity_count(c::Cell{Projector})
```

| Parameter | Meaning |
| --- | --- |
| `c` | Projector configuration of type `Cell{Projector}`. |

**Return value and side effects**<br>
Return the number `c.n` of `Site` events. Pass its sample mean and the full string length to `projector_energy`.

[`src/Cell.jl · L32`](../src/Cell.jl#L32) · [中文](functions_cn.md#api-site-identity-count) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-boundary-energy"></a>

### `boundary_energy`

Measure the local energy of a free projector endpoint for an equal-amplitude trial state.

```text
boundary_energy(c::Cell{Projector})
```

| Parameter | Meaning |
| --- | --- |
| `c` | A projector cell whose `initial` occupations and `model` specify the endpoint and Hamiltonian. |

**Return value and side effects**<br>
Return a sample of the total energy `−LΩ/2 − δ∑ᵢnᵢ + ∑ᵢ<ⱼ Vᵢⱼ nᵢnⱼ`. Average these samples directly.

[`src/Cell.jl · L74`](../src/Cell.jl#L74) · [中文](functions_cn.md#api-boundary-energy) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="api-check-cell"></a>

### `check` · Cell

Replay the operators to check dimensions, site assignments, positive weights and consistency of the count.

```text
check(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Cell to validate. Thermal world lines must close. A projector string must have even length and contain no padding. |

**Return value and side effects**<br>
Return `"all proper"` on success or throw on failure. The original configuration is unchanged.

[`src/Cell.jl · L134`](../src/Cell.jl#L134) · [中文](functions_cn.md#api-check-cell) · [↑ Section](#obs) · [↑ Contents](#index)

<a id="energy"></a>

## 06 · Energy from operator counts

[↑ Contents](#index) · [中文](functions_cn.md#energy)

Energies refer to the whole system. Divide both energy and standard error by `model.L` for per-site results. Pass the count trace to [`block_stats`](#api-block-stats) with the appropriate `transform`.

<a id="api-finite-energy"></a>

### `finite_energy`

Estimate total thermal energy from the mean SSE expansion order.

```text
finite_energy(model::SSEModel, β::Real, mean_n::Real)
```

| Parameter | Meaning |
| --- | --- |
| `model` | `SSEModel` used to produce the trace. |
| `β` | Finite positive inverse temperature used for sampling. |
| `mean_n` | Finite nonnegative mean of `expansion_order`, excluding padding. |

**Return value and side effects**<br>
Returns `model.shift - mean_n/β`. Can be used in a mean transform for `block_stats`.

[`src/Model.jl · L138`](../src/Model.jl#L138) · [中文](functions_cn.md#api-finite-energy) · [↑ Section](#energy) · [↑ Contents](#index)

<a id="api-projector-energy"></a>

### `projector_energy`

Estimate total energy from the mean number of single-site identity operators in a projector string.

```text
projector_energy(model::SSEModel, K::Integer, mean_m::Real)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Model used for sampling, with `Ω>0`. |
| `K` | Full string length used for the counts, equal to `params.M`. This function requires `K>0`. The projector sampler also requires even length. |
| `mean_m` | Mean of `site_identity_count` in `(0,K]`. Average the count before taking its reciprocal. |

**Return value and side effects**<br>
Returns `model.shift - (K/mean_m)*(model.L*model.Ω/2)`. With `block_stats` the transform is applied to each leave-one-block-out mean.

[`src/Model.jl · L144`](../src/Model.jl#L144) · [中文](functions_cn.md#api-projector-energy) · [↑ Section](#energy) · [↑ Contents](#index)

<a id="stats"></a>

## 07 · Uncertainty and autocorrelation

[↑ Contents](#index) · [中文](functions_cn.md#stats)

Both `blocksize` and `maxlag` count saved samples. With `thin=5` a block of length 20 spans 100 sweeps.

<a id="api-block-stats"></a>

### `block_stats`

Group consecutive samples in equal, disjoint blocks and estimate the error of a function of the mean by block jackknife.

```text
block_stats(
    samples::AbstractVector{<:Real};
    blocksize::Integer=isqrt(length(samples)), transform=identity)
```

| Parameter | Meaning |
| --- | --- |
| `samples` | Finite real trace in order of measurement, after warmup. |
| `blocksize` | Records per block, default `isqrt(length(samples))`. At least two full blocks must fit. Any trailing partial block is excluded from all statistics. |
| `transform` | Defaults to `identity`. Applied to the overall mean and each omission mean. Each result must be real and finite. Useful for the nonlinear projector energy. |

**Return value and side effects**<br>
Returns `estimate`, `stderr`, `nblocks`, `blocksize`, `used` and `discarded`. `std` is the sample standard deviation over complete blocks before transformation, with denominator `used−1`. The raw trace also gives the estimated integrated autocorrelation time `tau_int` and effective sample count `ess=used/(2tau_int)`. Both are `NaN` for a constant trace. Vary block size to check error stability.

[`src/Analysis.jl · L31`](../src/Analysis.jl#L31) · [中文](functions_cn.md#api-block-stats) · [↑ Section](#stats) · [↑ Contents](#index)

<a id="api-autocorrelation"></a>

### `autocorrelation`

Compute normalized autocorrelations starting at lag zero. Each lag sums centered products over the overlap and divides by the full sum of squared deviations.

```text
autocorrelation(samples::AbstractVector{<:Real}, maxlag::Integer)
```

| Parameter | Meaning |
| --- | --- |
| `samples` | Time-ordered real trace, finite after conversion to `Float64`. |
| `maxlag` | Largest lag, `0 ≤ maxlag < length(samples)`. One lag unit is a saved-sample interval, equivalent to `thin` sweeps. |

**Return value and side effects**<br>
Returns `maxlag+1` values. Index `k+1` is lag `k`. A nonconstant trace starts at 1. A constant trace gives all `NaN`.

[`src/Analysis.jl · L84`](../src/Analysis.jl#L84) · [中文](functions_cn.md#api-autocorrelation) · [↑ Section](#stats) · [↑ Contents](#index)

<a id="ed"></a>

## 08 · Exact diagonalization

[↑ Contents](#index) · [中文](functions_cn.md#ed)

Here $H = (\Omega/2)\sum_i X_i - \delta\sum_i n_i + \sum_{i<j} V_{ij} n_i n_j$. A local phase transformation gives the negative flip matrix elements used by SSE. It preserves spectra and occupation observables. Site 1 occupies the highest bit of the ED basis and the lowest bit of an endpoint mask.

<a id="api-hamiltonian"></a>

### `Hamiltonian`

Construct a dense occupation-basis Hamiltonian for exact diagonalization of small systems.

```text
Hamiltonian(lat::Lattice, Ω::Real, δ::Real)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Graph with at most 12 sites. Site 1 is the most significant basis bit. |
| `Ω` | Finite transverse drive of either sign. A single-site flip has matrix element `+Ω/2`. |
| `δ` | Finite uniform detuning contributing `−δ∑ᵢnᵢ`. |

**Return value and side effects**<br>
Returns a `2^L × 2^L` matrix of `Float64` values. Its diagonal also includes `Vᵢⱼ nᵢnⱼ` once per pair. Storage grows as `4^L`.

[`src/Lattice.jl · L109`](../src/Lattice.jl#L109) · [中文](functions_cn.md#api-hamiltonian) · [↑ Section](#ed) · [↑ Contents](#index)

<a id="api-exact-energy"></a>

### `exact_energy`

Compute a reference total energy by dense exact diagonalization.

```text
exact_energy(lat::Lattice, Ω::Real, δ::Real; β::Real=Inf)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Interaction graph with at most 12 sites. |
| `Ω` | Finite drive of either sign in the convention of `Hamiltonian`. |
| `δ` | Finite uniform detuning in the same energy units as the couplings. |
| `β` | Inverse temperature. The default `Inf` selects the ground state. Finite values may be nonnegative, with zero giving the infinite-temperature mean. |

**Return value and side effects**<br>
Returns the total energy. Divide by `lat.L` for energy per site.

[`src/Lattice.jl · L140`](../src/Lattice.jl#L140) · [中文](functions_cn.md#api-exact-energy) · [↑ Section](#ed) · [↑ Contents](#index)

<a id="renyi"></a>

## 09 · Second Rényi entropy

[↑ Contents](#index) · [中文](functions_cn.md#renyi)

In `renyi2_entropy(model, 4)` the integer 4 gives the power `K`. Use `renyi2_entropy(model; A=4)` for the first four sites, or `A=[4]` for site 4 alone.

| `method` | Sampling and limits | Diagnostics |
| --- | --- | --- |
| [`:dynamic`](#dynamic) | All prefixes together. Use basic updates when `L>64`. | `trips`, `move_rate`, `enhanced` |
| [`:swap`](#swap) | Separate sectors combined through neighboring ratios. | `sectors` |
| [`:equilibrium`](#equilibrium) | Independent λ windows per cut. Requires `L≤64`. | `cuts[j].min_ess_fraction` |
| [`:endpoint`](#endpoint) | Contract endpoints from four distinct chains. Requires `L≤64`. | `plugin`, `jackknife_corrected` |

Use `status` to interpret an estimate. Diagnostics vary by method. Empty and full regions can return exact results directly. Finite-sample estimates are left unclipped.

| `status` | Meaning |
| --- | --- |
| `:exact` | Empty or full region. The pure-state entropy is exactly zero. |
| `:no_overlap` | No finite entropy estimate. Check overlap across runs or sectors. |
| `:outside_physical_range` | Outside `0 ≤ S₂ ≤ min(l,L−l) ln 2`, allowing a rounding tolerance of `10⁻¹²`. |
| `:no_error_estimate` | Finite entropy with no finite standard error. |
| `:weak_signal` | Entropy is at most twice its estimated standard error. |
| `:ok` | Passed these checks. Verify projection and sampling convergence separately. |

<a id="api-renyi2-entropy-model"></a>

### `renyi2_entropy` · model

Run zero-temperature projector sampling for `S₂(A) = −ln Tr(ρ_A²)`. Passing just `model` measures the first half of the chain.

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

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `K` | Positive even power of the ket `(S I−H)^K\|+⟩`. One endpoint string or one replica arm contains `K` operators. Default `2ceil(Int,12model.shift)`. Increase K to check convergence. |
| `A` | An integer `l` in `0:L` selects the first `l` sites. Collections use the specified site order. Default `L÷2`. Use `A=[4]` for site 4 alone. |
| `sites` | Distinct site indices in the order to add them, for example `[1,3,5]`. |
| `method` | Choose `:dynamic` for dynamic SWAP (default), `:swap` for fixed SWAP ratios, `:equilibrium` for equilibrium increments or `:endpoint` for four-chain contractions. |
| `profile` | Default `false` returns the target cut. With `true`, also store every prefix of the supplied order, including the empty set. |
| `periodic` | Default `false`. Set to `true` on a uniform ring to enable translations. Include wraparound couplings when constructing the lattice. |
| `runs` | Independent chains per sector or window, default 8. Replica methods need at least 2. Endpoints require 4 for the estimate and 5 for its uncertainty. |
| `warmup` | Nonnegative number of discarded sweeps per chain, default 8000. |
| `keep` | Positive retained sweeps per chain. Defaults to 12000 for `:equilibrium` and 48000 otherwise. |
| `seed` | Nonnegative integer. The default draws a random `UInt32`. Specify it to reproduce the assignment of random streams. |
| `threaded` | Use available Julia threads for independent jobs when `true`. Choose `false` to run serially. |
| `enhanced` | Enabled for dynamic sampling by default at `L≤64`. Jointly update arm permutations and allowed translations. Use `false` for the basic paired-shift update. |
| `windows` | For equilibrium sampling, a positive number of windows per cut. Default `nothing` selects `ceil(Int,sqrt(l))` for each cut of length `l`. |
| `reweight` | Equilibrium sampling uses two-sided reweighting within each window by default (`:increment`). Choose `:wham` to solve the window normalizations jointly from the histograms. |
| `reflect` | Endpoint reflection averaging. Defaults to the value of `periodic` for endpoints and off otherwise. Requires couplings invariant under site reversal. |
| `kwargs` | Remaining keywords forwarded by the convenience methods. Omit options already provided positionally. |

**Return value and side effects**<br>
Returns a named tuple. `S2` is entropy in nats, `stderr` the whole-chain jackknife standard error, `purity` the purity and `l` the region size. `method`, `status` and `diagnostics` describe the estimator and its checks. With `profile=true`, `curve[l+1]` describes cut `l`. Otherwise `curve=nothing`.

[`src/entropy.jl · L251`](../src/entropy.jl#L251) · [`src/entropy.jl · L247`](../src/entropy.jl#L247) · [`src/entropy.jl · L249`](../src/entropy.jl#L249) · [`src/entropy.jl · L186`](../src/entropy.jl#L186) · [中文](functions_cn.md#api-renyi2-entropy-model) · [↑ Section](#renyi) · [↑ Contents](#index)

<a id="api-renyi2-entropy-saved-endpoints"></a>

### `renyi2_entropy` · saved endpoints

Reuse free projector endpoints to estimate pure-state entropy. Their frequencies estimate amplitudes. Midpoint configurations, thermal samples and averaged occupations are unsuitable.

```text
renyi2_entropy(
    chains, N::Integer, A;
    profile::Bool=false, periodic::Bool=false, reflect::Bool=periodic,
    seed::Integer=rand(UInt32), method::Symbol=:endpoint)
renyi2_entropy(chains, N::Integer; A=N÷2, kwargs...)
```

| Parameter | Meaning |
| --- | --- |
| `chains` | At least four independent chains of free endpoints from the same model and power. Each endpoint can be an `N`-bit vector, tuple or integer with site 1 in the low bit. Keep both ends of a string in the same chain. |
| `N` | System size, `1≤N≤64`. Here `A` defaults to `N÷2`. |
| `A` | Target region as a prefix length or ordered sequence of distinct sites. |
| `profile` | Default `false` returns the target cut. With `true`, also store every prefix of the supplied order, including the empty set. |
| `periodic` | Default `false`. Use `true` for independent random translations per endpoint after verifying translation symmetry. |
| `reflect` | Defaults to `periodic`. Include each reflected bit string in the same histogram only after checking reflection symmetry. |
| `seed` | Nonnegative integer. The default draws a random `UInt32`. Specify it to reproduce the assignment of random streams. |
| `method` | Only `:endpoint` is accepted. Other methods require fresh trajectories from a model. |
| `kwargs` | Forwards the above options when the third positional argument is omitted. |

**Return value and side effects**<br>
Returns a named tuple. `S2` is entropy in nats, `stderr` the whole-chain jackknife standard error, `purity` the purity and `l` the region size. `method`, `status` and `diagnostics` describe the estimator and its checks. With `profile=true`, `curve[l+1]` describes cut `l`. Otherwise `curve=nothing`. With four chains, a nontrivial cut has `stderr=NaN`.

[`src/entropy.jl · L254`](../src/entropy.jl#L254) · [`src/entropy.jl · L263`](../src/entropy.jl#L263) · [中文](functions_cn.md#api-renyi2-entropy-saved-endpoints) · [↑ Section](#renyi) · [↑ Contents](#index)

<a id="types"></a>

## 10 · Public types and fields

[↑ Contents](#index) · [中文](functions_cn.md#types)

[`Lattice`](#fields-lattice) · [`SSEModel`](#fields-ssemodel) · [`Operator`](#fields-operator) · [`Cell`](#fields-cell) · [`CellSlice`](#fields-cellslice)

Field lists follow declaration order and describe the storage layout. Use [`Lattice(L)`](#api-lattice), [`SSEModel(lat; …)`](#api-ssemodel) and the [sampler constructors](#step) to build consistent objects.

<a id="kinds"></a>

### `OperatorKind`

[`OperatorKind`](../src/Cell.jl#L1) is an enum backed by `UInt8`. The following table gives the site convention for `Operator(kind, sites)`.

| `kind` | `sites` | Action |
| --- | --- | --- |
| `Padding` | `(1,1)` | Empty thermal slot, stored as [`PAD`](../src/Cell.jl#L8) and excluded from expansion order. |
| `Site` | `(i,i)` | Single-site identity of weight `Ω/2`. Counts toward projector `c.n`. |
| `Flip` | `(i,i)` | Toggle occupation at site `i` with weight `Ω/2`. |
| `Bond` | `(i,j)`, `i<j` | Diagonal two-site operator with weight selected by incoming occupations. |

<a id="fields-lattice"></a>

### `Lattice` · fields

Storage for the interaction graph. Prefer `Lattice(L)` so the redundant representations stay consistent.

```text
Lattice(
    L::Int, M_ad::Matrix{Int}, M_int::Matrix{Float64}, Nbond::Int,
    bonds::Vector{NTuple{2, Int}})
```

| Field | Meaning |
| --- | --- |
| `L` | Number of sites. |
| `M_ad` | Symmetric `L × L` integer adjacency matrix. Registered edges are 1 and the diagonal is zero. |
| `M_int` | Symmetric `L × L` matrix of pair energies, zero for absent edges. |
| `Nbond` | Number of registered unordered pairs, including zero-strength edges. |
| `bonds` | Each pair occurs once as `(i,j)` with `i<j`. |

**Object and usage**<br>
Returns a mutable graph. Direct field construction bypasses the normal insertion steps. Use `check(lat)` before sampling.

[`src/Lattice.jl · L8`](../src/Lattice.jl#L8) · [中文](functions_cn.md#fields-lattice) · [↑ Section](#types) · [↑ Contents](#index)

<a id="fields-ssemodel"></a>

### `SSEModel` · fields

Low-level model fields. Build from `lat` in normal use to keep all caches consistent.

```text
SSEModel(
    L::Int, Ω::Float64, δ::Float64, ϵ::Float64, V::Matrix{Float64}, shift::Float64,
    weights::Matrix{Weights}, logweights::Matrix{Weights}, proposals::AliasTable)
```

| Field | Meaning |
| --- | --- |
| `L` | Number of sites. |
| `Ω` | Nonnegative Rabi frequency. |
| `δ` | On-site detuning. |
| `ϵ` | Regularization factor for diagonal shifts. |
| `V` | Copy of the full symmetric interaction matrix. |
| `shift` | Total shift `L*Ω/2 + ∑ᵢ<ⱼ Cᵢⱼ`. |
| `weights` | Four weights in `00,01,10,11` order per upper-triangular pair. |
| `logweights` | Natural logs of the weights, with `-Inf` for zero. |
| `proposals` | Alias table for site and pair candidates. |

**Object and usage**<br>
Stores these caches. `Weights` is the internal alias for `NTuple{4,Float64}`.

[`src/Model.jl · L80`](../src/Model.jl#L80) · [中文](functions_cn.md#fields-ssemodel) · [↑ Section](#types) · [↑ Contents](#index)

<a id="fields-operator"></a>

### `Operator` · fields

Store one immutable event in the operator string.

```text
Operator(kind::OperatorKind, sites::NTuple{2, Int})
```

| Field | Meaning |
| --- | --- |
| `kind` | Use `Padding`, `Site`, `Flip` or `Bond` for a placeholder, site identity, site flip or diagonal pair event. |
| `sites` | Pair of one-based site indices. Use `(i,j)` with `i < j` for bonds and `(i,i)` for site events. The built-in padding uses `(1,1)`. |

**Object and usage**<br>
Return an `Operator`. Use `check(c)` to check site assignments.

[`src/Cell.jl · L4`](../src/Cell.jl#L4) · [中文](functions_cn.md#fields-operator) · [↑ Section](#types) · [↑ Contents](#index)

<a id="fields-cell"></a>

### `Cell` · fields

Hold the current compressed configuration of one chain. Usually obtained from a sampler or measurement callback.

```text
Cell(model::SSEModel, boundary::B, initial::Vector{Bool}, ops::Vector{Operator}, n::Int)
```

| Field | Meaning |
| --- | --- |
| `model` | Read-only `SSEModel` supplying size, couplings and weights. |
| `boundary` | A `Thermal` or `Projector` object setting the imaginary-time boundary and count convention. |
| `initial` | Length-`L` Boolean vector of occupations before the first operator. |
| `ops` | The `M` operators in imaginary-time order. A projector string has positive even length and no padding. |
| `n` | Count of non-padding operators at finite temperature or of `Site` operators in a projector. |

**Object and usage**<br>
Return a mutable `Cell`. The sampler reuses it, so call `copy(c)` to retain a configuration.

[`src/Cell.jl · L23`](../src/Cell.jl#L23) · [中文](functions_cn.md#fields-cell) · [↑ Section](#types) · [↑ Contents](#index)

<a id="fields-cellslice"></a>

### `CellSlice` · fields

Represent an operator and the occupations immediately before and after it.

```text
CellSlice(
    kind::OperatorKind, sites::NTuple{2, Int}, in_stat::Vector{Bool},
    out_stat::Vector{Bool}, value::Float64)
```

| Field | Meaning |
| --- | --- |
| `kind` | Operator kind at this position. |
| `sites` | Two site indices for the operator. They coincide for a single-site operator. |
| `in_stat` | Length-`L` Boolean occupations before applying the operator. |
| `out_stat` | Length-`L` Boolean occupations after applying the operator. |
| `value` | SSE matrix-element weight for this event. |

**Object and usage**<br>
Return a `CellSlice`. Slices created with `c[p]` have occupation arrays that can be inspected and edited independently of the chain.

[`src/Cell.jl · L88`](../src/Cell.jl#L88) · [中文](functions_cn.md#fields-cellslice) · [↑ Section](#types) · [↑ Contents](#index)

<a id="base"></a>

## 11 · Indexing, copying and display

[↑ Contents](#index) · [中文](functions_cn.md#base)

[`Base.length`](#api-base-length) · [`Base.firstindex`](#api-base-firstindex) · [`Base.lastindex`](#api-base-lastindex) · [`Base.getindex`](#api-base-getindex) · [`Base.copy`](#api-base-copy) · [`Base.getproperty` · Cell](#api-base-getproperty-cell) · [`Base.getproperty` · CellSlice](#api-base-getproperty-cellslice) · [`Base.propertynames` · Cell](#api-base-propertynames-cell) · [`Base.propertynames` · CellSlice](#api-base-propertynames-cellslice) · [`Base.show`](#api-base-show)

<a id="api-base-length"></a>

### `Base.length`

Get the full operator-string length.

```text
Base.length(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | A configuration with either boundary condition. |

**Return value and side effects**<br>
Return `length(c.ops)`, equal to `c.M`, including any thermal padding.

[`src/Cell.jl · L33`](../src/Cell.jl#L33) · [中文](functions_cn.md#api-base-length) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-firstindex"></a>

### `Base.firstindex`

Resolve the first operator position for `c[begin]`.

```text
Base.firstindex(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | The `Cell` being indexed. |

**Return value and side effects**<br>
Return 1. Use `state_at(c, 0)` for the state before the first operator.

[`src/Cell.jl · L34`](../src/Cell.jl#L34) · [中文](functions_cn.md#api-base-firstindex) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-lastindex"></a>

### `Base.lastindex`

Resolve the last operator position for `c[end]`.

```text
Base.lastindex(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | The `Cell` being indexed. |

**Return value and side effects**<br>
Return the full string length `c.M`.

[`src/Cell.jl · L35`](../src/Cell.jl#L35) · [中文](functions_cn.md#api-base-lastindex) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-getindex"></a>

### `Base.getindex`

Inspect a single operator with `c[p]` or a contiguous interval with `c[r]`.

```text
Base.getindex(c::Cell, p::Int)
Base.getindex(c::Cell, r::UnitRange{Int})
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration to inspect. |
| `p` | One operator position in `1:c.M`. |
| `r` | In the range form, consecutive indices such as `2:5`. Nonempty ranges must lie within the string. |

**Return value and side effects**<br>
Return a `CellSlice` or an ordered vector of slices, respectively. Editing snapshot occupations leaves the sampler unchanged.

[`src/Cell.jl · L114`](../src/Cell.jl#L114) · [`src/Cell.jl · L128`](../src/Cell.jl#L128) · [中文](functions_cn.md#api-base-getindex) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-copy"></a>

### `Base.copy`

Preserve a configuration across subsequent sweeps.

```text
Base.copy(c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `c` | The current configuration to copy. |

**Return value and side effects**<br>
Return a new `Cell` with independent `initial` and `ops` arrays. The model and boundary object are shared.

[`src/Cell.jl · L36`](../src/Cell.jl#L36) · [中文](functions_cn.md#api-base-copy) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-getproperty-cell"></a>

### `Base.getproperty` · Cell

Support dot access to configuration fields and compatibility properties.

```text
Base.getproperty(c::Cell, key::Symbol)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration to read. |
| `key` | Property name. `M` gives the string length, `L` the site count, `type` the simulation type and `slices` all time slices. |

**Return value and side effects**<br>
Return the field or computed value. `c.type` is `"finite-T"` or `"zero-T"`. Each access to `c.slices` materializes every slice.

[`src/Cell.jl · L39`](../src/Cell.jl#L39) · [中文](functions_cn.md#api-base-getproperty-cell) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-getproperty-cellslice"></a>

### `Base.getproperty` · CellSlice

Read a slice field or the legacy operator type string.

```text
Base.getproperty(s::CellSlice, key::Symbol)
```

| Parameter | Meaning |
| --- | --- |
| `s` | The `CellSlice` to inspect. |
| `key` | Field name or compatibility property `:type`. |

**Return value and side effects**<br>
Return the field value. For `Padding, Site, Flip, Bond`, `s.type` returns `"0,0"`, `"1,a"`, `"-1,a"`, `"1,b"` respectively.

[`src/Cell.jl · L95`](../src/Cell.jl#L95) · [中文](functions_cn.md#api-base-getproperty-cellslice) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-propertynames-cell"></a>

### `Base.propertynames` · Cell

List configuration property names.

```text
Base.propertynames(c::Cell, private::Bool=false)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration to query. |
| `private` | Julia’s private-property flag, default `false`. Both values give the same list here. |

**Return value and side effects**<br>
Return a tuple of field symbols plus `M, L, type, slices`.

[`src/Cell.jl · L46`](../src/Cell.jl#L46) · [中文](functions_cn.md#api-base-propertynames-cell) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-propertynames-cellslice"></a>

### `Base.propertynames` · CellSlice

List the properties of a time slice.

```text
Base.propertynames(s::CellSlice, private::Bool=false)
```

| Parameter | Meaning |
| --- | --- |
| `s` | The `CellSlice` being queried. |
| `private` | Defaults to `false`. Passing `true` produces the same result. |

**Return value and side effects**<br>
Return a tuple of slice field names and `:type`.

[`src/Cell.jl · L99`](../src/Cell.jl#L99) · [中文](functions_cn.md#api-base-propertynames-cellslice) · [↑ Section](#base) · [↑ Contents](#index)

<a id="api-base-show"></a>

### `Base.show`

Print a compact configuration summary for inspection.

```text
Base.show(io::IO, c::Cell)
```

| Parameter | Meaning |
| --- | --- |
| `io` | Output stream receiving the text. |
| `c` | Configuration to display. |

**Return value and side effects**<br>
Write the simulation type, `L`, `M` and count `n` to `io` and return `nothing`.

[`src/Cell.jl · L129`](../src/Cell.jl#L129) · [中文](functions_cn.md#api-base-show) · [↑ Section](#base) · [↑ Contents](#index)

## Implementation details

Use these entries when reading or maintaining the implementation. Qualify unexported names, for example `RydbergQMC.draw` or `RydbergQMC.ReplicaSwap.SwapSampler`. A label `outer → local` marks a helper visible only within its enclosing function. Type parameters in field lists come from the corresponding struct.

The legacy entry points [FiniteTemperatureSSE.jl](../src/FiniteTemperatureSSE.jl) and [ZeroTemperatureSSE.jl](../src/ZeroTemperatureSSE.jl) load the same [RydbergQMC module](../src/RydbergQMC.jl). New scripts can use `using RydbergQMC` directly.

<a id="storage"></a>

## 12 · Sampler storage and internal types

[↑ Contents](#index) · [中文](functions_cn.md#storage)

[`Proposal`](#fn-model-2) · [`AliasTable`](#fn-model-7) · [`Thermal`](#fn-cell-14) · [`Projector`](#fn-cell-17) · [`Sampler`](#fn-updates-3) · [`OccupationPairs`](#fn-observations-12) · [`BlockMoments`](#fn-observations-74) · [`Measurement`](#fn-observations-103)

[`Boundary`](../src/Cell.jl#L13) is the abstract imaginary-time boundary type. `Thermal` closes the string in time and `Projector` leaves two free ends. The interaction graph sets the spatial boundary.

<a id="fn-model-2"></a>

### `Proposal` · fields

Store one candidate for diagonal-operator proposals.

```text
Proposal(sites::NTuple{2, Int}, envelope::Float64)
```

| Field | Meaning |
| --- | --- |
| `sites` | `(i,i)` for a single-site candidate or `(i,j)` for a pair. |
| `envelope` | Weight bound, `Ω/2` for a site or the largest of the four occupation weights for a bond. |

**Object and usage**<br>
Returns a `Proposal` without drawing a sample.

[`src/Model.jl · L2`](../src/Model.jl#L2) · [中文](functions_cn.md#fn-model-2) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-model-7"></a>

### `AliasTable` · fields

Storage for a Walker–Vose alias table.

```text
AliasTable(
    items::Vector{Proposal}, prob::Vector{Float64}, alt::Vector{Int}, total::Float64)
```

| Field | Meaning |
| --- | --- |
| `items` | Candidate vector of `Proposal` objects in table order. |
| `prob` | Probability of keeping each bucket’s own candidate. |
| `alt` | Index to use when the bucket rejects its own candidate. |
| `total` | Sum of the candidate envelopes. |

**Object and usage**<br>
Stores the supplied fields. Use `AliasTable(items)` to compute them automatically.

[`src/Model.jl · L7`](../src/Model.jl#L7) · [中文](functions_cn.md#fn-model-7) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-cell-14"></a>

### `Thermal` · fields

Represent periodic imaginary time for a finite-temperature configuration.

```text
Thermal(β::Float64)
```

| Field | Meaning |
| --- | --- |
| `β` | Inverse temperature in reciprocal energy units. The usual `thermal_sampler` entry point checks that it is positive and finite. |

**Object and usage**<br>
Return a `Thermal` boundary object storing `β`.

[`src/Cell.jl · L14`](../src/Cell.jl#L14) · [中文](functions_cn.md#fn-cell-14) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-cell-17"></a>

### `Projector` · fields

Mark the two free imaginary-time ends of a zero-temperature projector string.

```text
Projector()
```

This type has no fields.

**Object and usage**<br>
Return a fieldless `Projector` boundary object.

[`src/Cell.jl · L17`](../src/Cell.jl#L17) · [中文](functions_cn.md#fn-cell-17) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-updates-3"></a>

### `Sampler` · fields

Bundle the configuration, random stream and reusable update buffers of one Monte Carlo chain.

```text
Sampler(
    cell::Cell{B}, rng::R, state::Vector{Bool}, events::Vector{Vector{Int}},
    bits::Vector{Int})
```

| Field | Meaning |
| --- | --- |
| `cell` | Current mutable thermal or projector configuration. |
| `rng` | Random number generator for this chain. |
| `state` | Length-`L` Boolean workspace for propagating occupations during the diagonal pass. |
| `events` | A collection of `L` lists. Entry `i` holds the ordered positions of non-padding events touching site `i`. |
| `bits` | Length-`M` integer buffer. At bond positions it stores the two-site occupation code in `0:3`. Other entries are unused. |

**Object and usage**<br>
Return a `Sampler`. Use `thermal_sampler` or `projector_sampler` to initialize independent chains conveniently.

[`src/Updates.jl · L3`](../src/Updates.jl#L3) · [中文](functions_cn.md#fn-updates-3) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-observations-12"></a>

### `OccupationPairs` · fields

Represent a symmetric Boolean outer product with one occupation vector and evaluate entries on demand.

```text
OccupationPairs(occupations::Vector{Bool})
```

| Field | Meaning |
| --- | --- |
| `occupations` | Length-`L` `Vector{Bool}` in site order. The matrix shares this vector, so keep its contents fixed while reading the matrix. |

**Object and usage**<br>
Return a read-only lazy `L × L` matrix of type `OccupationPairs`. Changes to the backing vector affect subsequent reads. Use `Matrix(a)` to retain a separate dense matrix.

[`src/Observations.jl · L12`](../src/Observations.jl#L12) · [中文](functions_cn.md#fn-observations-12) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-observations-74"></a>

### `BlockMoments` · fields

Store online statistics for a scalar component in a fixed-size immutable record. Centering at the first sample limits precision loss for large offsets.

```text
BlockMoments(
    origin::Float64, mean::Float64, m2::Float64, partial::Float64, blockmean::Float64,
    blockm2::Float64)
```

| Field | Meaning |
| --- | --- |
| `origin` | First sample value. Initialize all fields to zero for an empty record. |
| `mean` | Running mean of samples after subtracting `origin`. |
| `m2` | Sum of squared deviations of samples from their mean. |
| `partial` | Running sum of `x − origin` in the unfinished block. |
| `blockmean` | Mean of the complete block means of `x − origin`. |
| `blockm2` | Sum of squared deviations of complete centered block means from `blockmean`. |

**Object and usage**<br>
Return a `BlockMoments` record. The caller supplies sample index and block size separately.

[`src/Observations.jl · L74`](../src/Observations.jl#L74) · [中文](functions_cn.md#fn-observations-74) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="fn-observations-103"></a>

### `Measurement` · fields

Hold samples, online moments or both for a scalar, vector or matrix observable. Each observable in a named tuple has separate storage.

```text
Measurement(
    shape::NTuple{N, Int}, samples::Union{Nothing, Matrix{Float64}},
    moments::Union{Nothing, Array{BlockMoments, N}})
```

| Field | Meaning |
| --- | --- |
| `shape` | Shape of one observation. Use `()` for a scalar, `(L,)` for a vector and `(L₁,L₂)` for a matrix. |
| `samples` | A `Float64` matrix with one row per sample and one column per component in Julia column-major order. Use `nothing` for statistics alone. |
| `moments` | Array of `BlockMoments` matching `shape`, zero-dimensional for a scalar. Use `nothing` for samples alone. |

**Object and usage**<br>
Return a `Measurement`. The record is immutable and the sampling loop writes into its arrays.

[`src/Observations.jl · L103`](../src/Observations.jl#L103) · [中文](functions_cn.md#fn-observations-103) · [↑ Section](#storage) · [↑ Contents](#index)

<a id="weights"></a>

## 13 · Weights and alias sampling

[↑ Contents](#index) · [中文](functions_cn.md#weights)

[`_finite_coupling`](#fn-lattice-22) · [`AliasTable`](#fn-model-14) · [`draw`](#fn-model-37) · [`pair_parameters`](#fn-model-44) · [`bond_shift`](#fn-model-52) · [`positive_beta`](#fn-model-131)

[`Weights`](../src/Model.jl#L42) is a tuple in `00, 01, 10, 11` order. Building an alias table takes linear time in the number of candidates. A draw selects one random bucket and compares once against its threshold to choose between the original item and its alias, giving `O(1)` time.

<a id="fn-lattice-22"></a>

### `_finite_coupling`

Convert an interaction strength to the internal floating-point representation.

```text
_finite_coupling(V::Real)
```

| Parameter | Meaning |
| --- | --- |
| `V` | Real energy that must remain finite after conversion. |

**Return value and side effects**<br>
Returns a `Float64`. Infinite values and NaNs raise `ArgumentError`.

[`src/Lattice.jl · L22`](../src/Lattice.jl#L22) · [中文](functions_cn.md#fn-lattice-22) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="fn-model-14"></a>

### `AliasTable`

Preprocess fixed candidate weights in linear time for repeated sampling.

```text
AliasTable(items::Vector{Proposal})
```

| Parameter | Meaning |
| --- | --- |
| `items` | Vector of candidates produced by the model. The usual path includes positive bounds only. A nonempty table requires a finite positive total. |

**Return value and side effects**<br>
The alias table retains `items`. Keep its contents and order unchanged after construction. An empty input gives an empty table with zero total mass, which cannot be sampled.

[`src/Model.jl · L14`](../src/Model.jl#L14) · [中文](functions_cn.md#fn-model-14) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="fn-model-37"></a>

### `draw`

Draw according to proposal bounds in `O(1)` time by selecting one bucket and testing one threshold.

```text
draw(rng, table::AliasTable)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | RNG for bucket selection and the threshold test. |
| `table` | A populated, nonempty `AliasTable`. |

**Return value and side effects**<br>
Returns a `Proposal`. Accepting a pair still depends on its current occupations.

[`src/Model.jl · L37`](../src/Model.jl#L37) · [中文](functions_cn.md#fn-model-37) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="fn-model-44"></a>

### `pair_parameters`

Distribute the uniform detuning over all unordered pairs, including unregistered pairs with zero coupling.

```text
pair_parameters(lat, δ, ϵ)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Graph with at least two sites. |
| `δ` | Finite on-site detuning. |
| `ϵ` | Finite nonnegative regularization factor for diagonal weights. |

**Return value and side effects**<br>
Returns `(d,e)` with `d=δ/(lat.L-1)` and `e=Float64(ϵ)`.

[`src/Model.jl · L44`](../src/Model.jl#L44) · [中文](functions_cn.md#fn-model-44) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="fn-model-52"></a>

### `bond_shift`

Compute a constant shift for one pair so all four diagonal weights are nonnegative.

```text
bond_shift(d, e, v)
```

| Parameter | Meaning |
| --- | --- |
| `d` | Detuning assigned to a pair, `δ/(L-1)`. |
| `e` | Regularization factor `ϵ`. |
| `v` | Pair interaction energy. |

**Return value and side effects**<br>
With `b=min(d,2d-v)`, returns `max(0,-b)+e*abs(b)`. When `b=0`, increasing `e` leaves this term unchanged.

[`src/Model.jl · L52`](../src/Model.jl#L52) · [中文](functions_cn.md#fn-model-52) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="fn-model-131"></a>

### `positive_beta`

Validate inverse temperature for thermal sampling and energy conversion.

```text
positive_beta(β)
```

| Parameter | Meaning |
| --- | --- |
| `β` | Must remain finite and strictly positive after conversion to `Float64`. |

**Return value and side effects**<br>
Returns the converted inverse temperature or throws `ArgumentError`.

[`src/Model.jl · L131`](../src/Model.jl#L131) · [中文](functions_cn.md#fn-model-131) · [↑ Section](#weights) · [↑ Contents](#index)

<a id="slices"></a>

## 14 · Reconstructing time slices

[↑ Contents](#index) · [中文](functions_cn.md#slices)

[`is_endpoint`](#fn-cell-9) · [`code`](#fn-cell-10) · [`weight`](#fn-cell-101) · [`snapshot`](#fn-cell-107) · [`snapshots`](#fn-cell-115)

<a id="fn-cell-9"></a>

### `is_endpoint`

Identify events that bound a world-line segment.

```text
is_endpoint(op)
```

| Parameter | Meaning |
| --- | --- |
| `op` | The `Operator` to inspect. |

**Return value and side effects**<br>
Return `true` for `Site` and `Flip` only.

[`src/Cell.jl · L9`](../src/Cell.jl#L9) · [中文](functions_cn.md#fn-cell-9) · [↑ Section](#slices) · [↑ Contents](#index)

<a id="fn-cell-10"></a>

### `code`

Encode two occupations as a zero-based bond-weight code.

```text
code(x::Bool, y::Bool)
code(state, i, j)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Boolean occupation of the first site, the high bit. |
| `y` | Boolean occupation of the second site, the low bit. |
| `state` | In the vector form, the Boolean occupations in site order. |
| `i` | Index of the site supplying the high bit. |
| `j` | Index of the site supplying the low bit. |

**Return value and side effects**<br>
Return an integer in `0:3` for `00, 01, 10, 11` respectively. Add one to index a Julia weight tuple.

[`src/Cell.jl · L10`](../src/Cell.jl#L10) · [`src/Cell.jl · L11`](../src/Cell.jl#L11) · [中文](functions_cn.md#fn-cell-10) · [↑ Section](#slices) · [↑ Contents](#index)

<a id="fn-cell-101"></a>

### `weight`

Evaluate a single SSE matrix element for given incoming occupations.

```text
weight(model, op, x)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Model supplying `Ω` and the bond-weight table. |
| `op` | Operator at this position. |
| `x` | Boolean occupations by site before this operator acts. |

**Return value and side effects**<br>
Return 1 for padding, `Ω/2` for a site event, or the bond weight selected by the two occupations.

[`src/Cell.jl · L101`](../src/Cell.jl#L101) · [中文](functions_cn.md#fn-cell-101) · [↑ Section](#slices) · [↑ Contents](#index)

<a id="fn-cell-107"></a>

### `snapshot`

Build a single time slice from a known incoming state.

```text
snapshot(c::Cell, p, before)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration supplying the model and operator string. |
| `p` | One-based operator position in `1:c.M`. |
| `before` | Boolean occupations after the first `p-1` operators. |

**Return value and side effects**<br>
Return a `CellSlice` retaining the input as `in_stat` and updating a copy to form the outgoing state.

[`src/Cell.jl · L107`](../src/Cell.jl#L107) · [中文](functions_cn.md#fn-cell-107) · [↑ Section](#slices) · [↑ Contents](#index)

<a id="fn-cell-115"></a>

### `snapshots`

Reconstruct consecutive slices by locating the start once and propagating forward.

```text
snapshots(c::Cell, r::UnitRange{Int})
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration supplying the initial state and operators. |
| `r` | Contiguous one-based operator range within `1:c.M` when nonempty. |

**Return value and side effects**<br>
Return a `Vector{CellSlice}`, empty for an empty range.

[`src/Cell.jl · L115`](../src/Cell.jl#L115) · [中文](functions_cn.md#fn-cell-115) · [↑ Section](#slices) · [↑ Contents](#index)

<a id="update"></a>

## 15 · Diagonal and world-line updates

[↑ Contents](#index) · [中文](functions_cn.md#update)

[`make_sampler`](#fn-updates-11) · [`propose_diagonal`](#fn-updates-37) · [`direct_diagonal`](#fn-updates-47) · [`diagonal!` · Sampler{Projector}](#fn-updates-66) · [`diagonal!` · Sampler{Thermal}](#fn-updates-81) · [`diagonal_sweep!`](#fn-updates-101) · [`toggle!`](#fn-updates-123) · [`event_at`](#fn-updates-133) · [`mask`](#fn-updates-134) · [`segment_logratio`](#fn-updates-136) · [`flip_segment!`](#fn-updates-151) · [`attempt!`](#fn-updates-167) · [`line_sweep!`](#fn-updates-177)

[`sweep!`](#api-sweep-mut) calls `diagonal_sweep!` to build event lists before applying `line_sweep!` to each site. Individual updates rely on event lists and bond codes consistent with the operator string.

<a id="fn-updates-11"></a>

### `make_sampler`

Allocate a chain’s initial configuration and work buffers.

```text
make_sampler(model, b, M, rng, initial)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. |
| `b` | The caller’s `Thermal(β)` or `Projector()` boundary. |
| `M` | Positive integer string length. The projector factory also checks that the length is even. |
| `rng` | Random number generator used for initialization and later updates. |
| `initial` | A collection of `model.L` occupations convertible to Boolean. Pass `nothing` to randomize the bits. |

**Return value and side effects**<br>
Return a new sampler. Thermal strings start with all padding and `n=0`. Projector strings start with `M` identities on site 1 and `n=M`.

[`src/Updates.jl · L11`](../src/Updates.jl#L11) · [中文](functions_cn.md#fn-updates-11) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-37"></a>

### `propose_diagonal`

Draw a diagonal candidate from the alias table and accept a bond with probability equal to its current weight divided by its envelope.

```text
propose_diagonal(rng, model, state)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | Random number generator for the proposal and acceptance test. |
| `model` | Model with a nonempty proposal table and bond weights. |
| `state` | Occupation vector entering this position. |

**Return value and side effects**<br>
Return a `Site` or accepted `Bond` operator, or the placeholder `PAD` on rejection.

[`src/Updates.jl · L37`](../src/Updates.jl#L37) · [中文](functions_cn.md#fn-updates-37) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-47"></a>

### `direct_diagonal`

Sample by summing diagonal weights directly after repeated projector proposal rejections.

```text
direct_diagonal(rng, model, x)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | Random number generator for the weighted interval and site selection. |
| `model` | Projector model supplying `Ω` and every pair weight. |
| `x` | Incoming occupations selecting the matrix element for each bond. |

**Return value and side effects**<br>
Return a `Site` or `Bond` operator with the same conditional distribution as rejection sampling. The scan costs quadratic time in the site count.

[`src/Updates.jl · L47`](../src/Updates.jl#L47) · [中文](functions_cn.md#fn-updates-47) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-66"></a>

### `diagonal!` · Sampler{Projector}

Update a projector position. Keep a `Flip` unchanged. For diagonal events, try up to 32 proposals and then sample directly if all were rejected.

```text
diagonal!(s::Sampler{Projector}, op)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Projector sampler whose `s.state` holds the occupations entering this position. |
| `op` | Current operator at the position. |

**Return value and side effects**<br>
Adjust the `Site` count in `s.cell.n` and return the operator for the caller to write back.

[`src/Updates.jl · L66`](../src/Updates.jl#L66) · [中文](functions_cn.md#fn-updates-66) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-81"></a>

### `diagonal!` · Sampler{Thermal}

Attempt a diagonal insertion or removal at one thermal position. Both directions use an attempt factor of `7/8`. A `Flip` stays in place.

```text
diagonal!(s::Sampler{Thermal}, op)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Thermal sampler supplying incoming occupations, inverse temperature, expansion order and proposals. |
| `op` | Placeholder, diagonal event or flip at the current position. |

**Return value and side effects**<br>
Update the non-padding count `s.cell.n` and return the operator for the caller to write back.

[`src/Updates.jl · L81`](../src/Updates.jl#L81) · [中文](functions_cn.md#fn-updates-81) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-101"></a>

### `diagonal_sweep!`

Make one diagonal update pass through the string, propagating occupations from `c.initial`.

```text
diagonal_sweep!(s::Sampler)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Thermal or projector sampler to update. |

**Return value and side effects**<br>
Update operators and counts in place, rebuild `events` and the bond entries of `bits`, and leave propagated occupations in `state`. Return `nothing`.

[`src/Updates.jl · L101`](../src/Updates.jl#L101) · [中文](functions_cn.md#fn-updates-101) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-123"></a>

### `toggle!`

Toggle an endpoint between `Site` and `Flip` during a segment flip.

```text
toggle!(c, p)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Configuration to modify. |
| `p` | String position that must contain a `Site` or `Flip`. |

**Return value and side effects**<br>
Replace `c.ops[p]` and return the new operator. Also update the `Site` count for a projector.

[`src/Updates.jl · L123`](../src/Updates.jl#L123) · [中文](functions_cn.md#fn-updates-123) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-133"></a>

### `event_at`

Look up a string position in one site’s event list, allowing a single wrap at a thermal boundary.

```text
event_at(list, k)
```

| Parameter | Meaning |
| --- | --- |
| `list` | Ordered list of non-padding event positions at the site. |
| `k` | One-based index from 1 through twice the list length. Indices in the second half wrap to the start. |

**Return value and side effects**<br>
Return the event’s position in the full operator string.

[`src/Updates.jl · L133`](../src/Updates.jl#L133) · [中文](functions_cn.md#fn-updates-133) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-134"></a>

### `mask`

Select the bond-occupation bit to toggle for a site flip.

```text
mask(op, site)
```

| Parameter | Meaning |
| --- | --- |
| `op` | A `Bond` operator connecting two sites. |
| `site` | Index of one of this bond’s two sites. |

**Return value and side effects**<br>
Return 2 for the first site or 1 for the second. XOR with the current bond code to toggle that bit.

[`src/Updates.jl · L134`](../src/Updates.jl#L134) · [中文](functions_cn.md#fn-updates-134) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-136"></a>

### `segment_logratio`

Compute the natural logarithm of the bond-weight ratio for a proposed world-line segment flip without changing the configuration.

```text
segment_logratio(s, site, lo, hi)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler with event lists and bond codes prepared by a diagonal pass. |
| `site` | Site carrying the proposed segment. |
| `lo` | Index of the first included bond event in `s.events[site]`. |
| `hi` | Inclusive last list index. One thermal wrap is allowed. The interval is empty for `lo > hi`. |

**Return value and side effects**<br>
Return the sum of `log(w_new) − log(w_old)` over bonds. An empty interval gives zero and a forbidden proposed weight gives `-Inf`.

[`src/Updates.jl · L136`](../src/Updates.jl#L136) · [中文](functions_cn.md#fn-updates-136) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-151"></a>

### `flip_segment!`

Apply an accepted segment flip and keep bond occupations and endpoint operators consistent.

```text
flip_segment!(s, site, lo, hi, left, right, touches_initial)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler to modify, with event lists and bond codes consistent with the current cell. |
| `site` | Site index to flip. |
| `lo` | First bond index to update in this site’s event list. |
| `hi` | Inclusive last bond index in the list. An empty interval or a single thermal wrap is allowed. |
| `left` | Left endpoint position in the full string, or zero when absent. |
| `right` | Right endpoint position in the full string, or zero when absent. |
| `touches_initial` | Whether the segment includes the initial state. If true, also toggle `s.cell.initial[site]`. |

**Return value and side effects**<br>
Update bond codes in place, toggle distinct nonzero endpoints, and adjust the initial state and projector count as needed. Identical endpoints cancel. Return `nothing`.

[`src/Updates.jl · L151`](../src/Updates.jl#L151) · [中文](functions_cn.md#fn-updates-151) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-167"></a>

### `attempt!`

Propose a segment flip with probability 1/2, then accept with Metropolis probability `min(1, exp(logratio))`.

```text
attempt!(s, site, lo, hi, left, right, touches_initial)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler providing the random stream, configuration and buffers. |
| `site` | Site carrying the segment. |
| `lo` | Starting index for bond weights in the site’s event list. |
| `hi` | Inclusive last bond index in the list. An empty interval has ratio one. |
| `left` | Left endpoint position in the string, or zero if absent. |
| `right` | Right endpoint position in the string, or zero if absent. |
| `touches_initial` | Whether acceptance should also flip this site in the initial state. |

**Return value and side effects**<br>
Call `flip_segment!` to change the configuration only on acceptance. Return `nothing` for every outcome.

[`src/Updates.jl · L167`](../src/Updates.jl#L167) · [中文](functions_cn.md#fn-updates-167) · [↑ Section](#update) · [↑ Contents](#index)

<a id="fn-updates-177"></a>

### `line_sweep!`

Partition one world line at its site events and attempt a flip for each segment.

```text
line_sweep!(s, site)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler after a diagonal pass. Thermal world lines wrap in time, while projector ends are free. |
| `site` | Site index in `1:s.cell.L` for this pass. |

**Return value and side effects**<br>
Update the cell and bond codes in place for accepted moves. A line with no endpoints forms one segment. Return `nothing`.

[`src/Updates.jl · L177`](../src/Updates.jl#L177) · [中文](functions_cn.md#fn-updates-177) · [↑ Section](#update) · [↑ Contents](#index)

<a id="loop"></a>

## 16 · Chain, measurement and validation helpers

[↑ Contents](#index) · [中文](functions_cn.md#loop)

[`sampling_int`](#fn-sampling-1) · [`run_chain`](#fn-sampling-8) · [`_checked_statistic`](#fn-analysis-2) · [`collect_measurements!`](#fn-sampling-39) · [`block_diagnostics`](#fn-analysis-70) · [`_occupation_slice`](#fn-observations-4) · [`Base.size`](#fn-observations-15) · [`Base.getindex`](#fn-observations-16) · [`_occupations`](#fn-observations-32) · [`prepare_observer`](#fn-observations-46) · [`accumulate_block`](#fn-observations-83) · [`make_output`](#fn-observations-109) · [`record_component!`](#fn-observations-122) · [`measure!`](#fn-observations-138) · [`sample_traces`](#fn-observations-159) · [`component_stats`](#fn-observations-164) · [`measurement_stats`](#fn-observations-174) · [`finish_output`](#fn-observations-187)

<a id="fn-sampling-1"></a>

### `sampling_int`

Read and validate an integer sampling option.

```text
sampling_int(p, key, default, minimum)
```

| Parameter | Meaning |
| --- | --- |
| `p` | Options such as a named tuple supporting `get`. |
| `key` | Field name such as `:warmup`. |
| `default` | Fallback for a missing key. Use `nothing` to make a field required. |
| `minimum` | Inclusive lower bound. |

**Return value and side effects**<br>
Returns an `Int`. Rejects booleans, values below the bound and nonintegers.

[`src/Sampling.jl · L1`](../src/Sampling.jl#L1) · [中文](functions_cn.md#fn-sampling-1) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-sampling-8"></a>

### `run_chain`

Advance a sampler from its current state, applying warmup, thinning, measurement and diagnostics.

```text
run_chain(
    s, params, observe::F;
    copy_cell::Bool=false, check_every::Integer=0, cutoff::Symbol=:warn,
    return_info::Bool=false, output::Symbol=:samples, blocksize=nothing) where F
```

| Parameter | Meaning |
| --- | --- |
| `s` | Initialized thermal or projector sampler, advanced in place. |
| `params` | Named tuple of sampling settings. The sampler already fixes the string length. |
| `params.Niter` | Required positive number of rows retained after warmup and thinning. |
| `params.warmup` | Nonnegative number of initial sweeps to discard, default 0. |
| `params.thin` | Positive number of sweeps per retained row, default 1. Total sweeps are `warmup + thin*Niter`. |
| `observe` | Once per retained row, `f(c)` returns a real scalar, vector, matrix or nested named tuple of these. Keep shapes, field names and field order fixed. A tuple or vector of callbacks requires one scalar per callback. |
| `output` | `:samples` (default) saves the trace, `:stats` keeps online statistics only, and `:both` returns `(; samples, stats)` for the same chain. |
| `blocksize` | Records per complete block for statistics. `nothing` uses `isqrt(params.Niter)`. Supply a positive integer allowing at least two blocks. Ignored for `:samples`. |
| `copy_cell` | Default `false` borrows the live cell. With `true`, copy mutable state once per recorded row. All its callbacks share that copy. |
| `check_every` | Consistency-check interval in sweeps, including warmup. A nonnegative integer, with 0 disabling checks by default. |
| `cutoff` | If the thermal peak order after warmup reaches `0.95M`, warn with `:warn` (default), throw with `:error` or suppress with `:ignore`. Projector runs never trigger the cutoff. |
| `return_info` | Default `false`. Set to `true` to return data with diagnostics. |

**Return value and side effects**<br>
`:samples` returns `Float64` arrays with `Niter` first. Named tuples store traces by field. Callback collections yield one column per function. `:stats` returns componentwise `mean`, `std`, `stderr`, `tau_int` and `ess` plus `nblocks`, `blocksize`, `used` and `discarded` for the run. Only statistics omit an incomplete tail. With `return_info=true` the chosen result is under `data` alongside `warmup`, `thin`, `sweeps`, `peak_count` and `near_cutoff`. The peak covers all post-warmup sweeps.

[`src/Sampling.jl · L8`](../src/Sampling.jl#L8) · [中文](functions_cn.md#fn-sampling-8) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-analysis-2"></a>

### `_checked_statistic`

Validate the statistic transform at one input mean.

```text
_checked_statistic(transform, x)
```

| Parameter | Meaning |
| --- | --- |
| `transform` | Function mapping a real mean to a real statistic. |
| `x` | Mean of retained samples or a leave-one-block-out mean. |

**Return value and side effects**<br>
Returns a finite `Float64`. Throws for non-real or nonfinite outputs.

[`src/Analysis.jl · L2`](../src/Analysis.jl#L2) · [中文](functions_cn.md#fn-analysis-2) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-sampling-39"></a>

### `collect_measurements!`

Advance through warmup and thinning. Infer the layout from the first retained row. Even `:both` calls the observer only once per row.

```text
collect_measurements!(
    s, observer::F, n, warmup, thin, total, copy_cell, check_every, output, b) where F
```

| Parameter | Meaning |
| --- | --- |
| `s` | Current sampler to advance in place. |
| `observer` | Callable prepared by `prepare_observer`, accepting the current cell. |
| `n` | Number of measurements after warmup and thinning. |
| `warmup` | Initial sweeps to discard. |
| `thin` | Sweeps per retained row. |
| `total` | Total sweeps, `warmup + n*thin`. |
| `copy_cell` | Default `false` borrows the live cell. With `true`, copy mutable state once per recorded row. All its callbacks share that copy. |
| `check_every` | Consistency-check interval in sweeps, including warmup. A nonnegative integer, with 0 disabling checks by default. |
| `output` | `:samples` (default) saves the trace, `:stats` keeps online statistics only, and `:both` returns `(; samples, stats)` for the same chain. |
| `b` | Zero for samples only, otherwise the validated block size. |

**Return value and side effects**<br>
Returns the result and peak count as a pair. The callback never runs during warmup.

[`src/Sampling.jl · L39`](../src/Sampling.jl#L39) · [中文](functions_cn.md#fn-sampling-39) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-analysis-70"></a>

### `block_diagnostics`

Estimate integrated autocorrelation time and effective sample count from raw and block-mean variances.

```text
block_diagnostics(rawvar, blockvar, used, b)
```

| Parameter | Meaning |
| --- | --- |
| `rawvar` | Sample variance of all observations in complete blocks. |
| `blockvar` | Sample variance across the complete block means. |
| `used` | Total number of records included. |
| `b` | Records in each equal-length block. |

**Return value and side effects**<br>
Returns `(tau_int, ess)` with `tau_int=b*blockvar/(2*rawvar)` and `ess=used/(2*tau_int)`. Zero raw variance makes both undefined (`NaN`). If only the block variance vanishes, returns `(0, NaN)`.

[`src/Analysis.jl · L70`](../src/Analysis.jl#L70) · [中文](functions_cn.md#fn-analysis-70) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-4"></a>

### `_occupation_slice`

Select the occupation measurement slice from the imaginary-time boundary condition.

```text
_occupation_slice(c::Cell{Thermal})
_occupation_slice(c::Cell{Projector})
```

| Parameter | Meaning |
| --- | --- |
| `c` | A thermal cell or a projector cell with an even number of operators. |

**Return value and side effects**<br>
Return the number of operators applied before measurement, zero for a thermal cell or `c.M÷2` for a projector cell.

[`src/Observations.jl · L4`](../src/Observations.jl#L4) · [`src/Observations.jl · L5`](../src/Observations.jl#L5) · [中文](functions_cn.md#fn-observations-4) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-15"></a>

### `Base.size`

Query the dimensions of a lazy pair-occupation matrix.

```text
Base.size(a::OccupationPairs)
```

| Parameter | Meaning |
| --- | --- |
| `a` | An `OccupationPairs` backed by a length-`L` occupation vector. |

**Return value and side effects**<br>
Return `(L, L)` without evaluating any matrix entries.

[`src/Observations.jl · L15`](../src/Observations.jl#L15) · [中文](functions_cn.md#fn-observations-15) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-16"></a>

### `Base.getindex`

Evaluate the occupation product in one configuration on access to `a[i,j]`.

```text
Base.getindex(a::OccupationPairs, i::Int, j::Int)
```

| Parameter | Meaning |
| --- | --- |
| `a` | Read-only `OccupationPairs` matrix to index. |
| `i` | Row site index in `1:size(a,1)`. |
| `j` | Column site index in `1:size(a,2)`. |

**Return value and side effects**<br>
Return a `Bool` that is true when both sites are excited. Each diagonal entry equals the corresponding site occupation.

[`src/Observations.jl · L16`](../src/Observations.jl#L16) · [中文](functions_cn.md#fn-observations-16) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-32"></a>

### `_occupations`

Assemble three occupation observables from a single Boolean vector.

```text
_occupations(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Nonempty `Vector{Bool}` in site order. It may be a working buffer overwritten at the next measurement. |

**Return value and side effects**<br>
Return a named tuple. The scalar `n` is the current excited fraction, `n_i` refers to `x` and `n_in_j` is its lazy outer product. Treat both arrays as read-only.

[`src/Observations.jl · L32`](../src/Observations.jl#L32) · [中文](functions_cn.md#fn-observations-32) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-46"></a>

### `prepare_observer`

Prepare a measurement callback with reusable storage for a single chain.

```text
prepare_observer(observe, c)
```

| Parameter | Meaning |
| --- | --- |
| `observe` | One callback or a nonempty tuple or vector of real scalar callbacks. A single callback can return multiple array observables in a named tuple. |
| `c` | Initial cell supplying the occupation buffer size and element type. Preparation makes no measurement calls. |

**Return value and side effects**<br>
For a callback collection, return a closure reusing a `Float64` vector. A direct `occupation_observables`, `n_i` or `n_in_j` callback gets a closure reusing a Boolean vector. The sampler consumes each result before reuse. Direct projector callbacks `n` and `density` also reuse a buffer. Other single callbacks are returned unchanged.

[`src/Observations.jl · L46`](../src/Observations.jl#L46) · [中文](functions_cn.md#fn-observations-46) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-83"></a>

### `accumulate_block`

Update the running mean and sum of squared deviations with one scalar observation. Update the moments of block means whenever a block closes.

```text
accumulate_block(a::BlockMoments, x, k, b)
```

| Parameter | Meaning |
| --- | --- |
| `a` | The `BlockMoments` for the preceding `k-1` samples. Start from an all-zero record. |
| `x` | New finite real sample of this component. |
| `k` | Consecutive sample index starting at one. |
| `b` | Fixed positive integer number of samples per block. |

**Return value and side effects**<br>
Return an updated `BlockMoments` and leave the input unchanged. Reset `partial` to zero when `k % b == 0`.

[`src/Observations.jl · L83`](../src/Observations.jl#L83) · [中文](functions_cn.md#fn-observations-83) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-109"></a>

### `make_output`

Allocate output storage using the shape and fields of the first retained observation.

```text
make_output(value, rows, b)
```

| Parameter | Meaning |
| --- | --- |
| `value` | A real scalar, vector, matrix or nonempty named tuple of these values, possibly nested. Subsequent observations must preserve shapes and field order. |
| `rows` | Number of raw sample rows. Set to zero for `output=:stats` and to `params.Niter` otherwise. |
| `b` | Positive integer block size for online statistics, or zero when storing only samples. |

**Return value and side effects**<br>
Return a `Measurement` or a named tuple preserving the input fields. Moments start at zero and sample storage is uninitialized. Use `measure!` to record the first sample as well.

[`src/Observations.jl · L109`](../src/Observations.jl#L109) · [中文](functions_cn.md#fn-observations-109) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-122"></a>

### `record_component!`

Record one real component of a measurement, updating samples and moments according to the output mode.

```text
record_component!(out, k, j, x, b, used)
```

| Parameter | Meaning |
| --- | --- |
| `out` | The `Measurement` for this scalar or array. |
| `k` | One-based retained sample index. |
| `j` | One-based component index in Julia column-major order. Use 1 for a scalar. |
| `x` | Real value convertible to `Float64`. Statistics require finite converted values even in the incomplete tail. |
| `b` | Block size, zero with statistics disabled. |
| `used` | Number of samples covered by complete blocks, zero in samples-only mode. |

**Return value and side effects**<br>
Write `out.samples[k,j]` when storing samples. Update `out.moments[j]` when collecting statistics and `k ≤ used`. Return `nothing`.

[`src/Observations.jl · L122`](../src/Observations.jl#L122) · [中文](functions_cn.md#fn-observations-122) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-138"></a>

### `measure!`

Check and record the full result of one callback, recursing through named tuple fields.

```text
measure!(out::Measurement, k, value, b, used)
measure!(out::NamedTuple, k, value, b, used)
```

| Parameter | Meaning |
| --- | --- |
| `out` | A `Measurement` or a corresponding nested named tuple allocated by `make_output`. |
| `k` | One-based index of the current retained sample. |
| `value` | Current observation. Scalars and arrays must match the initial shapes. Named tuple field names and order must stay fixed. |
| `b` | Samples per statistical block, zero when only storing samples. |
| `used` | Total samples in complete blocks for statistics, zero when statistics are disabled. |

**Return value and side effects**<br>
Write each component into `out` and return `nothing`. The callback can reuse its buffers on the next call.

[`src/Observations.jl · L138`](../src/Observations.jl#L138) · [`src/Observations.jl · L152`](../src/Observations.jl#L152) · [中文](functions_cn.md#fn-observations-138) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-159"></a>

### `sample_traces`

Restore flattened sample columns to arrays with the sample axis first.

```text
sample_traces(out)
```

| Parameter | Meaning |
| --- | --- |
| `out` | A `Measurement` or corresponding named tuple with completed sample storage for `:samples` or `:both`. |

**Return value and side effects**<br>
Return `Float64` arrays sharing the sample storage, preserving any named tuple fields. Each array has shape `(Niter, shape...)` including the incomplete tail.

[`src/Observations.jl · L159`](../src/Observations.jl#L159) · [中文](functions_cn.md#fn-observations-159) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-164"></a>

### `component_stats`

Compute the mean, sample dispersion, error of the mean and autocorrelation diagnostics for one component from complete blocks.

```text
component_stats(a::BlockMoments, used, b)
```

| Parameter | Meaning |
| --- | --- |
| `a` | The component’s `BlockMoments` accumulated over complete blocks only. |
| `used` | Number of samples used, a multiple of `b` and at least `2b`. |
| `b` | Positive integer number of samples per block, giving `B = used ÷ b` complete blocks. |

**Return value and side effects**<br>
Return `mean`, `std`, `stderr`, `tau_int` and `ess`. The raw sample standard deviation `std` uses variance denominator `used−1`. The standard error `stderr` is the sample standard deviation of block means divided by `√B`. Integrated autocorrelation time `tau_int` is in retained sample intervals. Effective sample size `ess` and `tau_int` are `NaN` for a constant trace.

[`src/Observations.jl · L164`](../src/Observations.jl#L164) · [中文](functions_cn.md#fn-observations-164) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-174"></a>

### `measurement_stats`

Summarize online statistics component by component, preserving the shape and nested fields of one observation.

```text
measurement_stats(out, used, b)
```

| Parameter | Meaning |
| --- | --- |
| `out` | A `Measurement` or corresponding named tuple containing online moments. |
| `used` | Sample count in complete blocks shared by all components. |
| `b` | Positive integer block size. At least two complete blocks are required. |

**Return value and side effects**<br>
Return a named tuple with top-level fields `mean`, `std`, `stderr`, `tau_int` and `ess`. For example, `r.mean.n_i` is the site mean vector and `r.stderr.n_in_j` gives elementwise errors for unconnected moments.

[`src/Observations.jl · L174`](../src/Observations.jl#L174) · [中文](functions_cn.md#fn-observations-174) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="fn-observations-187"></a>

### `finish_output`

Assemble one chain’s result in the requested output mode and attach block accounting to statistics.

```text
finish_output(out, output, total, used, b)
```

| Parameter | Meaning |
| --- | --- |
| `out` | Completed `Measurement` or named tuple from the sampling loop. |
| `output` | Validated output mode. Use `:samples` for raw samples, `:stats` for online statistics or `:both` for both. |
| `total` | Total retained sample count `params.Niter` after warmup and thinning. |
| `used` | Samples used for statistics, `total − total % b`. Set to zero for samples alone. |
| `b` | Block size for online statistics, zero for samples alone. |

**Return value and side effects**<br>
Return all samples, statistics or a named tuple with `samples` and `stats`. Statistics also include `blocksize`, `nblocks`, `used` and `discarded`. Only statistics omit the incomplete tail. Raw samples retain all `total` rows.

[`src/Observations.jl · L187`](../src/Observations.jl#L187) · [中文](functions_cn.md#fn-observations-187) · [↑ Section](#loop) · [↑ Contents](#index)

<a id="wrapper"></a>

## 17 · Entropy dispatch and results

[↑ Contents](#index) · [中文](functions_cn.md#wrapper)

[`_entropy_sites`](#fn-entropy-8) · [`_check_entropy_symmetry`](#fn-entropy-27) · [`_entropy_order`](#fn-entropy-40) · [`_entropy_runs`](#fn-entropy-55) · [`_entropy_start`](#fn-entropy-65) · [`_entropy_row`](#fn-entropy-73) · [`_entropy_result`](#fn-entropy-81) · [`_entropy_endpoint`](#fn-entropy-85) · [`_entropy_dynamic`](#fn-entropy-95) · [`_entropy_swap`](#fn-entropy-108) · [`_entropy_increment`](#fn-entropy-122) · [`_entropy_increment → nw`](#fn-entropy-124)

<a id="fn-entropy-8"></a>

### `_entropy_sites`

Normalize a region specification into a site order.

```text
_entropy_sites(A, n)
```

| Parameter | Meaning |
| --- | --- |
| `A` | An integer `l` in `0:L` selects the first `l` sites. Collections use the specified site order. Default `L÷2`. Use `A=[4]` for site 4 alone. |
| `n` | Total number of sites. |

**Return value and side effects**<br>
Returns an integer vector. Rejects Boolean indices, duplicate sites and out-of-range values.

[`src/entropy.jl · L8`](../src/entropy.jl#L8) · [中文](functions_cn.md#fn-entropy-8) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-27"></a>

### `_check_entropy_symmetry`

Verify requested symmetries before launching jobs.

```text
_check_entropy_symmetry(model, periodic, reflect)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `periodic` | Default `false`. Set to `true` on a uniform ring to enable translations. Include wraparound couplings when constructing the lattice. |
| `reflect` | Whether to check symmetry under reversal. |

**Return value and side effects**<br>
Returns `nothing` on success. A mismatch in the requested coupling symmetry raises `ArgumentError`.

[`src/entropy.jl · L27`](../src/entropy.jl#L27) · [中文](functions_cn.md#fn-entropy-27) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-40"></a>

### `_entropy_order`

Place the requested sites first so the sampling kernels can operate on prefixes.

```text
_entropy_order(model, sites, periodic)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `sites` | Distinct site indices in the order to add them, for example `[1,3,5]`. |
| `periodic` | Default `false`. Set to `true` on a uniform ring to enable translations. Include wraparound couplings when constructing the lattice. |

**Return value and side effects**<br>
Reuses the original model and shift flag for prefixes and equivalent translations on a ring. Otherwise returns a permuted model with shifts disabled.

[`src/entropy.jl · L40`](../src/entropy.jl#L40) · [中文](functions_cn.md#fn-entropy-40) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-55"></a>

### `_entropy_runs`

Dispatch independent sampling tasks.

```text
_entropy_runs(f, jobs, threaded)
```

| Parameter | Meaning |
| --- | --- |
| `f` | Callback taking a job index. Each invocation should write its own output slots. |
| `jobs` | Number of jobs indexed by `1:jobs`. |
| `threaded` | Use available Julia threads for independent jobs when `true`. Choose `false` to run serially. |

**Return value and side effects**<br>
Runs every callback serially or in parallel. Callbacks store the results. Returns `nothing`.

[`src/entropy.jl · L55`](../src/entropy.jl#L55) · [中文](functions_cn.md#fn-entropy-55) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-65"></a>

### `_entropy_start`

Vary the starting states across independent replica runs.

```text
_entropy_start(n, run)
```

| Parameter | Meaning |
| --- | --- |
| `n` | Total number of sites. |
| `run` | One-based run number, cycling every four chains. |

**Return value and side effects**<br>
Cycles through `nothing` for random starts, aligned odd-site patterns, two empty states and opposite staggered patterns.

[`src/entropy.jl · L65`](../src/entropy.jl#L65) · [中文](functions_cn.md#fn-entropy-65) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-73"></a>

### `_entropy_row`

Convert one cut estimate to the common result format and flag numerical issues.

```text
_entropy_row(l, n, s, se)
```

| Parameter | Meaning |
| --- | --- |
| `l` | Sites in the region. |
| `n` | Total number of sites. |
| `s` | Raw second Rényi entropy. |
| `se` | Estimated standard error. |

**Return value and side effects**<br>
Returns `(l,S2,stderr,purity,status)`. Empty and full regions have exactly zero entropy. Other estimates are left unclipped.

[`src/entropy.jl · L73`](../src/entropy.jl#L73) · [中文](functions_cn.md#fn-entropy-73) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-81"></a>

### `_entropy_result`

Assemble the requested cut and optional curve for the public interface.

```text
_entropy_result(method, rows, profile, diagnostics)
```

| Parameter | Meaning |
| --- | --- |
| `method` | Estimator symbol. |
| `rows` | Nonempty sequence of cut records ending at the requested region. |
| `profile` | Default `false` returns the target cut. With `true`, also store every prefix of the supplied order, including the empty set. |
| `diagnostics` | Settings and estimator-specific diagnostics. |

**Return value and side effects**<br>
Returns a named tuple. `S2` is entropy in nats, `stderr` the whole-chain jackknife standard error, `purity` the purity and `l` the region size. `method`, `status` and `diagnostics` describe the estimator and its checks. With `profile=true`, `curve[l+1]` describes cut `l`. Otherwise `curve=nothing`.

[`src/entropy.jl · L81`](../src/entropy.jl#L81) · [中文](functions_cn.md#fn-entropy-81) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-85"></a>

### `_entropy_endpoint`

Contract normalized endpoint histograms across independent runs.

```text
_entropy_endpoint(ensemble, sites, profile, info)
```

| Parameter | Meaning |
| --- | --- |
| `ensemble` | Per-chain frequency data produced by `Endpoint.ensemble`. |
| `sites` | Distinct site indices in the order to add them, for example `[1,3,5]`. |
| `profile` | Default `false` returns the target cut. With `true`, also store every prefix of the supplied order, including the empty set. |
| `info` | Recorded run count, seed and symmetry settings. |

**Return value and side effects**<br>
Returns the common entropy result with the pooled-histogram `plugin` value and `jackknife_corrected` estimate in diagnostics.

[`src/entropy.jl · L85`](../src/entropy.jl#L85) · [中文](functions_cn.md#fn-entropy-85) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-95"></a>

### `_entropy_dynamic`

Accumulate conditional probabilities for all prefix lengths in one extended ensemble.

```text
_entropy_dynamic(model, m, cfg, threaded, enhanced)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `m` | Largest nontrivial prefix length. |
| `cfg` | Sampling settings. `K` is the power per arm, `runs` counts chains per group, `warmup` and `keep` count discarded and retained sweeps per chain, `seed` initializes streams and `periodic` controls translations. |
| `threaded` | Use available Julia threads for independent jobs when `true`. Choose `false` to run serially. |
| `enhanced` | Enabled for dynamic sampling by default at `L≤64`. Jointly update arm permutations and allowed translations. Use `false` for the basic paired-shift update. |

**Return value and side effects**<br>
Returns estimates and diagnostics. `trips` counts completed `0→m→0` excursions per chain and `move_rate` is the fraction of sweeps changing length.

[`src/entropy.jl · L95`](../src/entropy.jl#L95) · [中文](functions_cn.md#fn-entropy-95) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-108"></a>

### `_entropy_swap`

Sample each prefix sector separately and combine forward and backward bridge estimates.

```text
_entropy_swap(model, m, cfg, threaded)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `m` | Largest nontrivial prefix length. |
| `cfg` | Sampling settings. `K` is the power per arm, `runs` counts chains per group, `warmup` and `keep` count discarded and retained sweeps per chain, `seed` initializes streams and `periodic` controls translations. |
| `threaded` | Use available Julia threads for independent jobs when `true`. Choose `false` to run serially. |

**Return value and side effects**<br>
Returns the profile and a sector count of `sectors=m+1`.

[`src/entropy.jl · L108`](../src/entropy.jl#L108) · [中文](functions_cn.md#fn-entropy-108) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-122"></a>

### `_entropy_increment`

Run equilibrium windows for one cut, combine histograms and estimate uncertainty.

```text
_entropy_increment(model, l, cfg, threaded, windows, reweight)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Precomputed `SSEModel`. Zero-temperature projection requires `Ω>0`. |
| `l` | Size of this nontrivial region. |
| `cfg` | Sampling settings. `K` is the power per arm, `runs` counts chains per group, `warmup` and `keep` count discarded and retained sweeps per chain, `seed` initializes streams and `periodic` controls translations. |
| `threaded` | Use available Julia threads for independent jobs when `true`. Choose `false` to run serially. |
| `windows` | For equilibrium sampling, a positive number of windows per cut. Default `nothing` selects `ceil(Int,sqrt(l))` for each cut of length `l`. |
| `reweight` | Equilibrium sampling uses two-sided reweighting within each window by default (`:increment`). Choose `:wham` to solve the window normalizations jointly from the histograms. |

**Return value and side effects**<br>
Returns a cut record plus the window count, reweighting method and minimum effective fraction. The fraction measures overlap without correcting for autocorrelation.

[`src/entropy.jl · L122`](../src/entropy.jl#L122) · [中文](functions_cn.md#fn-entropy-122) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="fn-entropy-124"></a>

### `_entropy_increment → nw`

Choose the window count used for sampling and random-stream offsets.

```text
nw(k)
```

| Parameter | Meaning |
| --- | --- |
| `k` | Positive prefix length. |

**Return value and side effects**<br>
Returns the fixed window count from the enclosing call or `ceil(Int,sqrt(k))`.

[`src/entropy.jl · L124`](../src/entropy.jl#L124) · [中文](functions_cn.md#fn-entropy-124) · [↑ Section](#wrapper) · [↑ Contents](#index)

<a id="swap"></a>

## 18 · Fixed-region SWAP and ratios

[↑ Contents](#index) · [中文](functions_cn.md#swap) · `RydbergQMC.ReplicaSwap`

[`SwapSampler` · fields](#fn-entropy-swap-11) · [`SwapSampler`](#fn-entropy-swap-28) · [`rot`](#fn-entropy-swap-42) · [`compatible`](#fn-entropy-swap-43) · [`translate!`](#fn-entropy-swap-57) · [`prepare!`](#fn-entropy-swap-73) · [`logadd`](#fn-entropy-swap-97) · [`logpair`](#fn-entropy-swap-101) · [`sigmoid`](#fn-entropy-swap-102) · [`bridge`](#fn-entropy-swap-108) · [`heatbath!`](#fn-entropy-swap-114) · [`swap_sweep!`](#fn-entropy-swap-131) · [`check_arms`](#fn-entropy-swap-167) · [`check_swap`](#fn-entropy-swap-183) · [`sector_means`](#fn-entropy-swap-188) · [`jk`](#fn-entropy-swap-200) · [`ratio_profile`](#fn-entropy-swap-210)

Two replicas use four arms ordered `L1,L2,R1,R2`, each directed from the seam to a free endpoint. The first `l` sites connect across replicas and all remaining sites connect within each replica.

<a id="fn-entropy-swap-11"></a>

### `ReplicaSwap.SwapSampler` · fields

Store the replica connections at the measurement seam and the four projector arms.

```text
SwapSampler(
    arms::NTuple{4, A}, rng::R, n::Int, l::Int, periodic::Bool, shifts::NTuple{4, Int})
```

| Field | Meaning |
| --- | --- |
| `arms` | Four projector samplers ordered `L₁,L₂,R₁,R₂`, each directed from the seam to a free end. |
| `rng` | Random generator shared by all arms and seam updates. |
| `n` | Number of sites per replica. |
| `l` | Current swapped prefix length in `0:n`. |
| `periodic` | Whether to enable translations on a uniform ring. |
| `shifts` | Four cyclic offsets in `0:n-1`, in the same order as `arms`. |

**Object and usage**<br>
Mutable state. The first `l` sites connect across replicas and the remaining sites connect within each replica.

[`src/entropy/swap.jl · L11`](../src/entropy/swap.jl#L11) · [中文](functions_cn.md#fn-entropy-swap-11) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-28"></a>

### `ReplicaSwap.SwapSampler`

Build a two-replica projector sampler for a specified SWAP region.

```text
SwapSampler(
    model::SSEModel, K::Integer, l::Integer;
    rng=Random.default_rng(), periodic=false, initial=nothing)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Shared `SSEModel` with `Ω > 0`. |
| `K` | Positive even projection power per arm. Each replica contains `2K` operators. |
| `l` | Swapped region `1:l`, with `0 ≤ l ≤ model.L`. |
| `rng` | Generator for this chain, defaulting to Julia’s task-local generator. |
| `periodic` | Off by default. Enable only if the couplings are exactly invariant under cyclic shifts. |
| `initial` | Pair of initial left-arm occupation vectors, each of length `model.L`. The default `nothing` draws both at random. |

**Return value and side effects**<br>
Return a `SwapSampler` with matching right arms and all four offsets initially zero.

[`src/entropy/swap.jl · L28`](../src/entropy/swap.jl#L28) · [中文](functions_cn.md#fn-entropy-swap-28) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-42"></a>

### `ReplicaSwap.rot`

Map a seam site to the local site index of a shifted arm.

```text
rot(i, k, n)
```

| Parameter | Meaning |
| --- | --- |
| `i` | One-based seam site index. |
| `k` | Cyclic offset in `0:n-1`. |
| `n` | Number of sites on the ring. |

**Return value and side effects**<br>
Return `mod1(i+k,n)`. The implementation wraps once, so the caller must respect the input ranges.

[`src/entropy/swap.jl · L42`](../src/entropy/swap.jl#L42) · [中文](functions_cn.md#fn-entropy-swap-42) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-43"></a>

### `ReplicaSwap.compatible`

Check whether proposed shifts preserve the current prefix wiring at every site.

```text
compatible(s, shifts)
```

| Parameter | Meaning |
| --- | --- |
| `s` | A `SwapSampler` supplying the occupations and current length `l`. |
| `shifts` | Four proposed offsets in arm order, each in `0:s.n-1`. |

**Return value and side effects**<br>
Return a Boolean. A valid proposal matches the two crossed pairs inside the prefix and both direct pairs outside it. State is unchanged.

[`src/entropy/swap.jl · L43`](../src/entropy/swap.jl#L43) · [中文](functions_cn.md#fn-entropy-swap-43) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-57"></a>

### `ReplicaSwap.translate!`

Propose independent translations of the replicas, then a common translation of all arms.

```text
translate!(s)
```

| Parameter | Meaning |
| --- | --- |
| `s` | A translation-invariant `SwapSampler`. The proposals use `s.rng` and the current offsets. |

**Return value and side effects**<br>
Update `s.shifts` for each compatible proposal. Operator strings stay in place. Return `nothing`.

[`src/entropy/swap.jl · L57`](../src/entropy/swap.jl#L57) · [中文](functions_cn.md#fn-entropy-swap-57) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-73"></a>

### `ReplicaSwap.prepare!`

Update segments beyond the first single-site operator and prepare weights for the joint seam heat bath.

```text
prepare!(arm, i)
```

| Parameter | Meaning |
| --- | --- |
| `arm` | A projector arm whose event lists are current after the diagonal sweep. |
| `i` | Local site index on this arm after applying its offset. |

**Return value and side effects**<br>
Update interior segments in place. Return a named tuple `(i, hi, right, x, v0, v1)`. The first segment has bit `x` and spans event indices `1:hi`. The right operator position `right=0` marks a free end. `v0,v1` are log weights relative to the current bit.

[`src/entropy/swap.jl · L73`](../src/entropy/swap.jl#L73) · [中文](functions_cn.md#fn-entropy-swap-73) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-97"></a>

### `ReplicaSwap.logadd`

Compute the log of a sum of two nonnegative weights stably.

```text
logadd(a, b)
```

| Parameter | Meaning |
| --- | --- |
| `a` | Natural log of the first weight, with `-Inf` for zero. |
| `b` | Natural log of the second weight, also allowing `-Inf`. |

**Return value and side effects**<br>
Return `log(exp(a)+exp(b))`, or `-Inf` if both weights vanish.

[`src/entropy/swap.jl · L97`](../src/entropy/swap.jl#L97) · [中文](functions_cn.md#fn-entropy-swap-97) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-101"></a>

### `ReplicaSwap.logpair`

Sum over the shared occupations 0 and 1 allowed for two connected arms.

```text
logpair(x, y)
```

| Parameter | Meaning |
| --- | --- |
| `x` | First arm’s seam record with fields `v0,v1`. |
| `y` | Partner arm’s seam record at the same physical site. |

**Return value and side effects**<br>
Return `logadd(x.v0+y.v0, x.v1+y.v1)`, the log of the total paired weight.

[`src/entropy/swap.jl · L101`](../src/entropy/swap.jl#L101) · [中文](functions_cn.md#fn-entropy-swap-101) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-102"></a>

### `ReplicaSwap.sigmoid`

Convert a difference of log weights to a heat-bath probability without exponential overflow.

```text
sigmoid(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Target log weight minus the competing log weight. |

**Return value and side effects**<br>
Return `1/(1+exp(-x))`. Negative and positive infinity yield 0 and 1 respectively.

[`src/entropy/swap.jl · L102`](../src/entropy/swap.jl#L102) · [中文](functions_cn.md#fn-entropy-swap-102) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-108"></a>

### `ReplicaSwap.bridge`

Compute the conditional probability of the alternative wiring under equal prior odds.

```text
bridge(x, y, z, w, swapped)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Record from `prepare!` for the left arm of replica 1. |
| `y` | Left-arm record of replica 2 at the same site. |
| `z` | Right-arm record of replica 1. |
| `w` | Right-arm record of replica 2. |
| `swapped` | Pass `true` for a currently crossed site and `false` for a direct site. |

**Return value and side effects**<br>
Return the alternative weight divided by the combined weight of both wirings. The wiring stays unchanged.

[`src/entropy/swap.jl · L108`](../src/entropy/swap.jl#L108) · [中文](functions_cn.md#fn-entropy-swap-108) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-114"></a>

### `ReplicaSwap.heatbath!`

Resample the common bit of an already connected pair of seam segments.

```text
heatbath!(rng, a, b, x, y)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | Generator for this heat-bath draw. |
| `a` | First projector arm of the pair. |
| `b` | Projector arm connected to `a`. |
| `x` | First arm’s seam record from `prepare!`. |
| `y` | Matching second-arm record, requiring `x.x == y.x`. |

**Return value and side effects**<br>
If the common bit changes, flip both seam segments and update endpoints and caches. Return `nothing`.

[`src/entropy/swap.jl · L114`](../src/entropy/swap.jl#L114) · [中文](functions_cn.md#fn-entropy-swap-114) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-131"></a>

### `ReplicaSwap.swap_sweep!`

Perform a diagonal sweep of all four arms and sitewise heat baths at a fixed SWAP length.

```text
swap_sweep!(s::SwapSampler, measure=true)
```

| Parameter | Meaning |
| --- | --- |
| `s` | The `SwapSampler` to advance. With periodic symmetry enabled, the sweep also proposes arm translations. |
| `measure` | Optional positional flag, default `true`, to measure the bridge probabilities for adding or removing one site. |

**Return value and side effects**<br>
Advance the sampler and return named fields `forward` and `backward` for `l+1` and `l-1`. Missing directions return zero. Both are zero when measurement is disabled.

[`src/entropy/swap.jl · L131`](../src/entropy/swap.jl#L131) · [中文](functions_cn.md#fn-entropy-swap-131) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-167"></a>

### `ReplicaSwap.check_arms`

Validate operator counts, matrix elements and cached bond occupations on each arm.

```text
check_arms(arms)
```

| Parameter | Meaning |
| --- | --- |
| `arms` | Collection of projector arms to replay, usually the four-arm tuple. |

**Return value and side effects**<br>
Return `true` on success. Raise an error on an invalid configuration or disagreement with the cached bits.

[`src/entropy/swap.jl · L167`](../src/entropy/swap.jl#L167) · [中文](functions_cn.md#fn-entropy-swap-167) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-183"></a>

### `ReplicaSwap.check_swap`

Check the current prefix wiring and the internal consistency of all four arms.

```text
check_swap(s::SwapSampler)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Sampler with the current offsets and SWAP length. |

**Return value and side effects**<br>
Return `true` on success or raise an error for inconsistent wiring or arm state.

[`src/entropy/swap.jl · L183`](../src/entropy/swap.jl#L183) · [中文](functions_cn.md#fn-entropy-swap-183) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-188"></a>

### `ReplicaSwap.sector_means`

Run one chain at a fixed SWAP length and average the two bridge probabilities.

```text
sector_means(s, warmup, keep)
```

| Parameter | Meaning |
| --- | --- |
| `s` | The sector’s `SwapSampler`, left in its final state. |
| `warmup` | Nonnegative number of initial sweeps to discard. |
| `keep` | Positive number of subsequent sweeps to average. |

**Return value and side effects**<br>
Check the sampler at the end and return a pair of mean probabilities, forward first and backward second.

[`src/entropy/swap.jl · L188`](../src/entropy/swap.jl#L188) · [中文](functions_cn.md#fn-entropy-swap-188) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-200"></a>

### `ReplicaSwap.jk`

Compute a jackknife standard error from leave-one-out estimates.

```text
jk(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Collection of scalar estimates recomputed after omitting one independent chain at a time. |

**Return value and side effects**<br>
Return the standard error, or `NaN` for fewer than two estimates.

[`src/entropy/swap.jl · L200`](../src/entropy/swap.jl#L200) · [中文](functions_cn.md#fn-entropy-swap-200) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="fn-entropy-swap-210"></a>

### `ReplicaSwap.ratio_profile`

Accumulate prefix entropies from adjacent-sector bridge ratios. Joint omissions within each sector retain covariance.

```text
ratio_profile(forward, backward)
```

| Parameter | Meaning |
| --- | --- |
| `forward` | An `(m+1) × runs` matrix. Row `l+1` contains run means for growing length `l` by one site. Sectors are independent. |
| `backward` | Same shape, with means for removing one site. Corresponding entries must use the same trajectory, with at least two runs per sector. |

**Return value and side effects**<br>
Return a vector of named tuples `(l, S2, stderr)` for lengths `0:m`. A missing required overlap after any deletion raises an error.

[`src/entropy/swap.jl · L210`](../src/entropy/swap.jl#L210) · [中文](functions_cn.md#fn-entropy-swap-210) · [↑ Section](#swap) · [↑ Contents](#index)

<a id="dynamic"></a>

## 19 · Dynamic SWAP regions

[↑ Contents](#index) · [中文](functions_cn.md#dynamic) · `RydbergQMC.DynamicSwap`

[`DynamicSampler` · fields](#fn-entropy-dynamic-11) · [`DynamicSampler`](#fn-entropy-dynamic-21) · [`bits`](#fn-entropy-dynamic-30) · [`rotate`](#fn-entropy-dynamic-37) · [`interval`](#fn-entropy-dynamic-41) · [`current_interval`](#fn-entropy-dynamic-50) · [`enumerate!`](#fn-entropy-dynamic-67) · [`redraw!`](#fn-entropy-dynamic-101) · [`redraw_cut!` · DynamicSampler](#fn-entropy-dynamic-116) · [`OrbitSampler` · fields](#fn-entropy-dynamic-130) · [`orbit_from_state`](#fn-entropy-dynamic-140) · [`OrbitSampler`](#fn-entropy-dynamic-146) · [`bucket`](#fn-entropy-dynamic-149) · [`orbit_counts!`](#fn-entropy-dynamic-151) · [`redraw_orbit!`](#fn-entropy-dynamic-211) · [`redraw_cut!` · OrbitSampler](#fn-entropy-dynamic-233) · [`sample!`](#fn-entropy-dynamic-241) · [`profile`](#fn-entropy-dynamic-265)

The prefix length `l` varies within `0:m`. Seam occupations determine the allowed lengths. `DynamicSampler` performs basic updates. `OrbitSampler` also enumerates arm permutations and allowed translations.

<a id="fn-entropy-dynamic-11"></a>

### `DynamicSwap.DynamicSampler` · fields

Hold the basic dynamic SWAP state and workspace for resampling the prefix length.

```text
DynamicSampler(
    swap::S, m::Int, choices::Vector{NTuple{4, Int}},
    rotations::Vector{NTuple{4, UInt64}}, counts::Vector{Int})
```

| Field | Meaning |
| --- | --- |
| `swap` | A `SwapSampler` with the current prefix length and four projector arms. |
| `m` | Largest allowed prefix length. |
| `choices` | Buffer of candidate tuples `(u,v,lo,hi)` with two replica offsets and an inclusive interval of legal lengths. |
| `rotations` | Cache of both left-arm bit strings and within-replica left/right XOR masks at each offset. |
| `counts` | Difference array of length `m+2`. Its first `l+1` entries sum to the number of legal choices at length `l`. |

**Object and usage**<br>
The struct holds mutable buffers that are reused on each draw.

[`src/entropy/dynamic.jl · L11`](../src/entropy/dynamic.jl#L11) · [中文](functions_cn.md#fn-entropy-dynamic-11) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-21"></a>

### `DynamicSwap.DynamicSampler`

Set up the basic dynamic sampler with equal prior weight for each prefix length.

```text
DynamicSampler(
    model::SSEModel, K::Integer, m::Integer;
    rng=Random.default_rng(), periodic=false, initial=nothing, l=0)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Projector `SSEModel` with `Ω > 0`. |
| `K` | Positive even number of operators per projector arm. |
| `m` | Maximum swapped length, satisfying `0 ≤ m ≤ model.L`. |
| `rng` | Generator shared by arm and length updates, defaulting to Julia’s task-local generator. |
| `periodic` | Off by default. Enable only on a uniform ring. The two arms within each replica share an offset. |
| `initial` | Pair of initial left-arm occupation vectors, each of length `model.L`. The default `nothing` generates them randomly. |
| `l` | Starting SWAP length in `0:m`, default 0. |

**Return value and side effects**<br>
Return a `DynamicSampler`. On open chains or systems over 64 sites, the length redraw keeps the current offsets.

[`src/entropy/dynamic.jl · L21`](../src/entropy/dynamic.jl#L21) · [中文](functions_cn.md#fn-entropy-dynamic-21) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-30"></a>

### `DynamicSwap.bits`

Pack one arm’s binary seam occupations into a machine word.

```text
bits(a)
```

| Parameter | Meaning |
| --- | --- |
| `a` | One-based binary occupation vector of length at most 64. |

**Return value and side effects**<br>
Return a `UInt64` with site 1 in the least significant bit and site `i` at bit `i-1`.

[`src/entropy/dynamic.jl · L30`](../src/entropy/dynamic.jl#L30) · [中文](functions_cn.md#fn-entropy-dynamic-30) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-37"></a>

### `DynamicSwap.rotate`

Rotate the occupied site range of a bit string right by one position.

```text
rotate(x, n)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Occupation mask with all bits above the low `n` bits cleared. |
| `n` | Site count from 1 to 64. |

**Return value and side effects**<br>
Return the rotated mask with the old low bit moved to bit `n-1`.

[`src/entropy/dynamic.jl · L37`](../src/entropy/dynamic.jl#L37) · [中文](functions_cn.md#fn-entropy-dynamic-37) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-41"></a>

### `DynamicSwap.interval`

Find all SWAP lengths compatible with the seam at a fixed pair of replica offsets.

```text
interval(x, y, z1, z2, m)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Shifted `UInt64` occupation mask of replica 1’s left arm. |
| `y` | Shifted mask of replica 2’s left arm. |
| `z1` | XOR of replica 1’s shifted left and right masks. |
| `z2` | Corresponding left/right XOR mask for replica 2. |
| `m` | Maximum admissible prefix length in `0:n`. |

**Return value and side effects**<br>
Return inclusive bounds `(lo,hi)`. The last required cross sets the lower bound and the first required direct connection limits the upper bound. An empty interval has `lo > hi`.

[`src/entropy/dynamic.jl · L41`](../src/entropy/dynamic.jl#L41) · [中文](functions_cn.md#fn-entropy-dynamic-41) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-50"></a>

### `DynamicSwap.current_interval`

Scan sites directly for allowed prefix boundaries while holding offsets fixed.

```text
current_interval(s, m)
```

| Parameter | Meaning |
| --- | --- |
| `s` | A compatible `SwapSampler` with paired offsets within each replica. |
| `m` | Last site to scan, with `s.l ≤ m ≤ s.n`. |

**Return value and side effects**<br>
Return the legal inclusive interval `(lo,hi)` containing the current length. This scan works beyond 64 sites.

[`src/entropy/dynamic.jl · L50`](../src/entropy/dynamic.jl#L50) · [中文](functions_cn.md#fn-entropy-dynamic-50) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-67"></a>

### `DynamicSwap.enumerate!`

Enumerate compatible replica offsets and prefix lengths and count their multiplicities.

```text
enumerate!(d::DynamicSampler)
```

| Parameter | Meaning |
| --- | --- |
| `d` | Basic `DynamicSampler` with the current seam and reusable enumeration buffers. |

**Return value and side effects**<br>
Update the candidate records and length difference array. Return `(nc,total)`, the number of valid intervals and the sum of their sizes.

[`src/entropy/dynamic.jl · L67`](../src/entropy/dynamic.jl#L67) · [中文](functions_cn.md#fn-entropy-dynamic-67) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-101"></a>

### `DynamicSwap.redraw!`

Draw a pair of replica offsets and a length uniformly from the enumerated legal combinations.

```text
redraw!(d::DynamicSampler, nc, total)
```

| Parameter | Meaning |
| --- | --- |
| `d` | Basic sampler just processed by `enumerate!`. |
| `nc` | Number of valid interval records at the start of the buffer. |
| `total` | Total legal combinations from the same enumeration, used as the upper draw limit. |

**Return value and side effects**<br>
Update `d.swap.shifts` and `d.swap.l`. Return `nothing`.

[`src/entropy/dynamic.jl · L101`](../src/entropy/dynamic.jl#L101) · [中文](functions_cn.md#fn-entropy-dynamic-101) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-116"></a>

### `DynamicSwap.redraw_cut!` · DynamicSampler

Enumerate intervals and jointly redraw the length and paired offsets in the basic sampler.

```text
redraw_cut!(d::DynamicSampler)
```

| Parameter | Meaning |
| --- | --- |
| `d` | A `DynamicSampler` with offsets paired within each replica. |

**Return value and side effects**<br>
Update the length, offsets and buffers. Return the total legal count used to normalize the length histogram.

[`src/entropy/dynamic.jl · L116`](../src/entropy/dynamic.jl#L116) · [中文](functions_cn.md#fn-entropy-dynamic-116) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-130"></a>

### `DynamicSwap.OrbitSampler` · fields

Store the enhanced dynamic SWAP state and workspace for matching arm translations and permutations.

```text
OrbitSampler(
    swap::S, m::Int, counts::Vector{Int}, rot::Matrix{UInt64}, periods::Vector{Int},
    heads::Vector{Int}, links::Vector{NTuple{3, Int}}, choices::Vector{NTuple{7, Int}})
```

| Field | Meaning |
| --- | --- |
| `swap` | A `SwapSampler` with the current wiring and arm states. |
| `m` | Largest allowed prefix length. |
| `counts` | Difference array of length `m+2` for compatible counts by length. |
| `rot` | A `4 × n` mask table with distinct rotations of one arm per row. |
| `periods` | Number of distinct rotations per arm, all one on an open chain. |
| `heads` | Head indices for XOR-mask hash buckets, with zero for empty buckets. |
| `links` | Records of rotation indices for arms 2 and 4 and the next entry in the same bucket. |
| `choices` | Each record holds the cumulative count, upper cut bound, permutation index and four rotation indices. |

**Object and usage**<br>
Internal state object whose buffers are reused on every joint draw.

[`src/entropy/dynamic.jl · L130`](../src/entropy/dynamic.jl#L130) · [中文](functions_cn.md#fn-entropy-dynamic-130) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-140"></a>

### `DynamicSwap.orbit_from_state`

Build enhanced sampling buffers around the current basic sampler state.

```text
orbit_from_state(s::DynamicSampler)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Basic `DynamicSampler` with at most 64 sites. |

**Return value and side effects**<br>
Return an `OrbitSampler` sharing the original `swap` and `counts`. Continue with the enhanced sampler alone because its updates may break the paired-offset invariant.

[`src/entropy/dynamic.jl · L140`](../src/entropy/dynamic.jl#L140) · [中文](functions_cn.md#fn-entropy-dynamic-140) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-146"></a>

### `DynamicSwap.OrbitSampler`

Build an enhanced dynamic sampler directly from a model and allow the four arms to be re-paired.

```text
OrbitSampler(model, K, m;kwargs...)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Projector `SSEModel` with `Ω > 0` and at most 64 sites. |
| `K` | Positive even projection power per arm. |
| `m` | Maximum SWAP length in `0:model.L`. |
| `kwargs` | Forwarded to `DynamicSampler` as generator `rng`, uniform-ring shift flag `periodic=false`, initial occupation pair `initial=nothing` and starting cut `l=0`. |
| `rng` | Generator shared by arm and length updates, defaulting to Julia’s task-local generator. |
| `periodic` | Off by default. Enable only on a uniform ring. The two arms within each replica share an offset. |
| `initial` | Pair of initial left-arm occupation vectors, each of length `model.L`. The default `nothing` generates them randomly. |
| `l` | Starting SWAP length in `0:m`, default 0. |

**Return value and side effects**<br>
Return an `OrbitSampler`. Open chains still sample arm permutations. Independent translations require a uniform ring.

[`src/entropy/dynamic.jl · L146`](../src/entropy/dynamic.jl#L146) · [中文](functions_cn.md#fn-entropy-dynamic-146) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-149"></a>

### `DynamicSwap.bucket`

Map an arm pair’s XOR mask to a bucket in the matching table.

```text
bucket(key, mask)
```

| Parameter | Meaning |
| --- | --- |
| `key` | The `UInt64` XOR of two shifted masks. |
| `mask` | Bucket count minus one. The count must be a power of two. |

**Return value and side effects**<br>
Return a one-based bucket index. Candidates in the same bucket still require a full mask comparison.

[`src/entropy/dynamic.jl · L149`](../src/entropy/dynamic.jl#L149) · [中文](functions_cn.md#fn-entropy-dynamic-149) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-151"></a>

### `DynamicSwap.orbit_counts!`

Match four arm rotations by sitewise parity. Hold arm 1 fixed and find legal cut intervals for all six permutations of the other arms.

```text
orbit_counts!(d::OrbitSampler)
```

| Parameter | Meaning |
| --- | --- |
| `d` | An `OrbitSampler` with all four seam occupation vectors available. |

**Return value and side effects**<br>
Rebuild rotation tables, hash matches, candidates and difference counts. Return the total legal count after collapsing repeated rotations of each bit string. Raise an error if no choice is legal.

[`src/entropy/dynamic.jl · L151`](../src/entropy/dynamic.jl#L151) · [中文](functions_cn.md#fn-entropy-dynamic-151) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-211"></a>

### `DynamicSwap.redraw_orbit!`

Jointly draw the prefix length, arm permutation and individual rotations. Restore offsets uniformly among equivalent rotations.

```text
redraw_orbit!(d, total)
```

| Parameter | Meaning |
| --- | --- |
| `d` | Enhanced sampler just processed by `orbit_counts!`. |
| `total` | Total legal count from that enumeration. |

**Return value and side effects**<br>
Update `d.swap.l`, `d.swap.arms` and `d.swap.shifts` in place. Return `nothing`.

[`src/entropy/dynamic.jl · L211`](../src/entropy/dynamic.jl#L211) · [中文](functions_cn.md#fn-entropy-dynamic-211) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-233"></a>

### `DynamicSwap.redraw_cut!` · OrbitSampler

Count legal permutations and translations and draw a new cut in the enhanced sampler.

```text
redraw_cut!(d::OrbitSampler)
```

| Parameter | Meaning |
| --- | --- |
| `d` | An `OrbitSampler` allowing independent shifts and re-pairing. Open chains only re-pair the arms. |

**Return value and side effects**<br>
Update arm order, offsets, length and buffers. Return the total count for normalizing the length histogram.

[`src/entropy/dynamic.jl · L233`](../src/entropy/dynamic.jl#L233) · [中文](functions_cn.md#fn-entropy-dynamic-233) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-241"></a>

### `DynamicSwap.sample!`

Alternate fixed-length sweeps with heat-bath draws of the cut. Accumulate conditional probabilities for all lengths at each retained sweep.

```text
sample!(histogram, d, warmup, keep)
```

| Parameter | Meaning |
| --- | --- |
| `histogram` | Floating-point vector of length `d.m+1`. Entry `l+1` represents length `l`. Supply zeros for a new chain. |
| `d` | Basic `DynamicSampler` or enhanced `OrbitSampler`. |
| `warmup` | Nonnegative number of warmup sweeps to discard. |
| `keep` | Positive number of measurement sweeps contributing probabilities. |

**Return value and side effects**<br>
Advance the sampler and add total mass `keep` to the histogram. Return `(trips,moves)` counting completed `0 → m → 0` trips and sweeps with a changed cut during measurement.

[`src/entropy/dynamic.jl · L241`](../src/entropy/dynamic.jl#L241) · [中文](functions_cn.md#fn-entropy-dynamic-241) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="fn-entropy-dynamic-265"></a>

### `DynamicSwap.profile`

Obtain the entropy profile from the probabilities of the empty and nonempty cuts using a whole-chain jackknife.

```text
profile(histogram)
```

| Parameter | Meaning |
| --- | --- |
| `histogram` | Accumulated probability matrix of size `(m+1) × runs`. Row `l+1` represents length `l`. Supply at least two columns from independent runs of equal length. |

**Return value and side effects**<br>
Return named tuples `(l,S2,stderr)` for cuts `0:m` with `S2=log(P(0)/P(l))`. Raise an error if a cut has zero total weight after any chain deletion.

[`src/entropy/dynamic.jl · L265`](../src/entropy/dynamic.jl#L265) · [中文](functions_cn.md#fn-entropy-dynamic-265) · [↑ Section](#dynamic) · [↑ Contents](#index)

<a id="endpoint"></a>

## 20 · Projector endpoints and four-chain contractions

[↑ Contents](#index) · [中文](functions_cn.md#endpoint) · `RydbergQMC.Endpoint`

[`packstate`](#fn-entropy-endpoint-10) · [`EndpointEnsemble` · fields](#fn-entropy-endpoint-28) · [`shift_rng`](#fn-entropy-endpoint-37) · [`record!`](#fn-entropy-endpoint-38) · [`normalize_histograms`](#fn-entropy-endpoint-51) · [`ensemble` · saved samples](#fn-entropy-endpoint-70) · [`ensemble` · model](#fn-entropy-endpoint-87) · [`ensemble → run!`](#fn-entropy-endpoint-93) · [`labels`](#fn-entropy-endpoint-120) · [`addproduct!`](#fn-entropy-endpoint-131) · [`contractions`](#fn-entropy-endpoint-151) · [`ratio_stats`](#fn-entropy-endpoint-189) · [`renyi2`](#fn-entropy-endpoint-216)

Each independent chain has a [`Histogram`](../src/entropy/endpoint.jl#L26), a `Dict{UInt64,Int}`. Retain the chain labels for contractions across four distinct chains and for leave-one-chain-out uncertainties.

<a id="fn-entropy-endpoint-10"></a>

### `Endpoint.packstate`

Validate and pack a single free-end configuration.

```text
packstate(x, n)
```

| Parameter | Meaning |
| --- | --- |
| `x` | A nonnegative integer mask (excluding `Bool`) or an `n`-element vector or tuple of zeros and ones. |
| `n` | Number of sites, from 1 to 64. |

**Return value and side effects**<br>
Returns a `UInt64` with site 1 in the least significant bit. Rejects excess bits, incorrect lengths and nonbinary entries.

[`src/entropy/endpoint.jl · L10`](../src/entropy/endpoint.jl#L10) · [中文](functions_cn.md#fn-entropy-endpoint-10) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-28"></a>

### `Endpoint.EndpointEnsemble` · fields

Store free-end frequencies by independent run. With an equal-weight trial state, the frequencies estimate nonnegative amplitudes normalized to sum to one.

```text
EndpointEnsemble(
    N::Int, masks::Vector{UInt64}, frequencies::Matrix{Float64}, reflect::Bool)
```

| Field | Meaning |
| --- | --- |
| `N` | Total number of sites. |
| `masks` | Distinct observed `UInt64` masks across all runs, one per row. |
| `frequencies` | Matrix indexed by mask row and run column. Each column sums to one. |
| `reflect` | Whether reflected configurations were included in the counts. |

**Object and usage**<br>
Constructs an `EndpointEnsemble`. Use `ensemble` to build it from data. The raw constructor assumes consistent fields.

[`src/entropy/endpoint.jl · L28`](../src/entropy/endpoint.jl#L28) · [中文](functions_cn.md#fn-entropy-endpoint-28) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-37"></a>

### `Endpoint.shift_rng`

Create a separate random stream for cyclic translations, leaving the projector stream unchanged.

```text
shift_rng(periodic, seed, r)
```

| Parameter | Meaning |
| --- | --- |
| `periodic` | Enable only when cyclic translation is a symmetry. |
| `seed` | Base seed shared across runs. |
| `r` | One-based run number. |

**Return value and side effects**<br>
Returns `Xoshiro(1_000_000_000 + seed + r)` when enabled, otherwise `nothing`.

[`src/entropy/endpoint.jl · L37`](../src/entropy/endpoint.jl#L37) · [中文](functions_cn.md#fn-entropy-endpoint-37) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-38"></a>

### `Endpoint.record!`

Count an endpoint and optionally its reflection in one run’s histogram.

```text
record!(h, x::UInt64, n, rng, reflect)
```

| Parameter | Meaning |
| --- | --- |
| `h` | Mutable dictionary mapping `UInt64` masks to integer counts. |
| `x` | Packed endpoint mask. |
| `n` | Number of active sites in the mask. |
| `rng` | Generator for a uniform random cyclic shift. Pass `nothing` to keep the original position. |
| `reflect` | If true, also count the site-reversed configuration after the optional shift. |

**Return value and side effects**<br>
Increments `h` in place and returns `nothing`. Reflection contributes a second count even for a symmetric mask.

[`src/entropy/endpoint.jl · L38`](../src/entropy/endpoint.jl#L38) · [中文](functions_cn.md#fn-entropy-endpoint-38) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-51"></a>

### `Endpoint.normalize_histograms`

Unify mask indices across runs and normalize counts independently in each run.

```text
normalize_histograms(hist, n, reflect)
```

| Parameter | Meaning |
| --- | --- |
| `hist` | At least four nonempty endpoint count dictionaries, one per independent run. |
| `n` | Number of sites. |
| `reflect` | Flag recording whether the histograms already include reflections. |

**Return value and side effects**<br>
Returns an `EndpointEnsemble` with zero frequency for masks absent in a given run.

[`src/entropy/endpoint.jl · L51`](../src/entropy/endpoint.jl#L51) · [中文](functions_cn.md#fn-entropy-endpoint-51) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-70"></a>

### `Endpoint.ensemble` · saved samples

Build an ensemble directly from saved free projector endpoints.

```text
ensemble(chains, n::Integer; periodic=false, reflect=false, seed=0)
```

| Parameter | Meaning |
| --- | --- |
| `chains` | At least four independent nonempty runs at the same model and projection power. Each contains integer masks or binary vectors or tuples. Keep both ends of a string in the same run. |
| `n` | Number of sites per endpoint, from 1 to 64. |
| `periodic` | Randomly rotate each endpoint if true. Off by default. Verify translation symmetry before enabling. |
| `reflect` | Include reflected configurations if true. Off by default. Verify reflection symmetry before enabling. |
| `seed` | Base seed for translations, default 0. |

**Return value and side effects**<br>
Returns a run-normalized `EndpointEnsemble` without generating new Monte Carlo trajectories.

[`src/entropy/endpoint.jl · L70`](../src/entropy/endpoint.jl#L70) · [中文](functions_cn.md#fn-entropy-endpoint-70) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-87"></a>

### `Endpoint.ensemble` · model

Run independent projector chains and accumulate frequencies from both free ends online.

```text
ensemble(
    model::SSEModel, K::Integer;
    runs, warmup, keep, seed, periodic=false, reflect=false, threaded=true)
```

| Parameter | Meaning |
| --- | --- |
| `model` | An `SSEModel` with at most 64 sites and `Ω > 0`. |
| `K` | Positive even number of operators in a free projector string. |
| `runs` | Number of independent runs, at least four. A jackknife error requires at least five. |
| `warmup` | Nonnegative number of discarded sweeps per run. |
| `keep` | Positive number of measured sweeps per run. |
| `seed` | Base seed. Projector run `r` uses `seed+r`. |
| `periodic` | Enable random translations on a uniform ring. Off by default. |
| `reflect` | Include reflected samples for a reflection-symmetric model. Off by default. |
| `threaded` | Defaults to `true`. Runs chains in parallel if multiple Julia threads are available. |

**Return value and side effects**<br>
Returns an `EndpointEnsemble`. Each chain contributes `2keep` correlated endpoints. Reflection averaging leaves the independent run count unchanged.

[`src/entropy/endpoint.jl · L87`](../src/entropy/endpoint.jl#L87) · [中文](functions_cn.md#fn-entropy-endpoint-87) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-93"></a>

### `ensemble → run!`

Local helper in the model overload of `ensemble`. Initialize, warm up and measure one chain at both ends.

```text
run!(r)
```

| Parameter | Meaning |
| --- | --- |
| `r` | Run index cycling through random, empty, even-site and odd-site initial occupations. |

**Return value and side effects**<br>
Updates the run’s own `hist[r]` and returns `nothing`.

[`src/entropy/endpoint.jl · L93`](../src/entropy/endpoint.jl#L93) · [中文](functions_cn.md#fn-entropy-endpoint-93) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-120"></a>

### `Endpoint.labels`

Group observed configurations by subsystem occupation and assign consecutive labels.

```text
labels(masks, subset)
```

| Parameter | Meaning |
| --- | --- |
| `masks` | Sequence of full-system masks. |
| `subset` | Bit mask with ones on selected sites, which may be disconnected. |

**Return value and side effects**<br>
Returns `(ids, count)` with a one-based label per input and the number of distinct patterns.

[`src/entropy/endpoint.jl · L120`](../src/entropy/endpoint.jl#L120) · [中文](functions_cn.md#fn-entropy-endpoint-120) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-131"></a>

### `Endpoint.addproduct!`

Accumulate the lower triangle of selected rows of `scale × UᵀVᵀ` in a packed buffer.

```text
addproduct!(dst, U, V, lo, hi, scale)
```

| Parameter | Meaning |
| --- | --- |
| `dst` | Writable vector packed by row, with room for at least `sum(lo:hi)` entries. |
| `U` | Sparse column matrix of shape `nb × na`, the transpose of the first amplitude matrix. |
| `V` | Second sparse amplitude matrix of shape `na × nb` with sorted row indices per column. |
| `lo` | First row to add, using one-based indexing. |
| `hi` | Last row to add, inclusive and at most `na`. |
| `scale` | Multiplicative weight, typically 0.5 for each symmetrized cross term. |

**Return value and side effects**<br>
Adds to `dst` in place and returns `nothing`. The caller initializes the buffer.

[`src/entropy/endpoint.jl · L131`](../src/entropy/endpoint.jl#L131) · [中文](functions_cn.md#fn-entropy-endpoint-131) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-151"></a>

### `Endpoint.contractions`

Compute pairwise Frobenius inner products of symmetrized reduced matrices in tiles.

```text
contractions(e, subset, pairs)
```

| Parameter | Meaning |
| --- | --- |
| `e` | An `EndpointEnsemble` of amplitude frequencies by run. |
| `subset` | Subsystem mask. The implementation uses the side with fewer distinct observed patterns for the reduced matrix. |
| `pairs` | List of unordered run pairs `(i,j)` with one-based indices. |

**Return value and side effects**<br>
Returns `(G, plugin)`. The Gram matrix has order `length(pairs)+1`, with the last index reserved for the mean amplitude. `plugin` is the entropy diagnostic computed from that mean.

[`src/entropy/endpoint.jl · L151`](../src/entropy/endpoint.jl#L151) · [中文](functions_cn.md#fn-entropy-endpoint-151) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-189"></a>

### `Endpoint.ratio_stats`

Convert four-run contraction ratios into purity, entropy and a delete-one-run jackknife error.

```text
ratio_stats(num, den, nsmall, plugin)
```

| Parameter | Meaning |
| --- | --- |
| `num` | Numerator sums. The first entry uses all combinations and entry `r+1` omits run `r`. |
| `den` | Normalization sums matching the length and order of `num`. |
| `nsmall` | Site count on the smaller side of the partition, setting the upper bound `nsmall*log(2)`. |
| `plugin` | Entropy from mean frequencies, passed through for comparison. |

**Return value and side effects**<br>
Returns `S2`, `stderr`, `purity`, `plugin`, `jackknife_corrected` and `status`. The error and bias-corrected estimate are `NaN` with fewer than five runs or any nonpositive required sum.

[`src/entropy/endpoint.jl · L189`](../src/entropy/endpoint.jl#L189) · [中文](functions_cn.md#fn-entropy-endpoint-189) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="fn-entropy-endpoint-216"></a>

### `Endpoint.renyi2`

Estimate subsystem Rényi-2 entropy by summing all three pairings of each set of four distinct runs.

```text
renyi2(e::EndpointEnsemble, sites)
```

| Parameter | Meaning |
| --- | --- |
| `e` | Normalized `EndpointEnsemble`. |
| `sites` | Distinct integer site indices in `1:e.N`, excluding `Bool`. |

**Return value and side effects**<br>
Returns the named tuple described under `ratio_stats`. Empty and full sets have zero entropy and error and unit purity. Other estimates are left unclipped.

[`src/entropy/endpoint.jl · L216`](../src/entropy/endpoint.jl#L216) · [中文](functions_cn.md#fn-entropy-endpoint-216) · [↑ Section](#endpoint) · [↑ Contents](#index)

<a id="equilibrium"></a>

## 21 · Equilibrium increments and reweighting

[↑ Contents](#index) · [中文](functions_cn.md#equilibrium) · `RydbergQMC.EquilibriumIncrement`

[`window_grid`](#fn-entropy-equilibrium-8) · [`window_grid → grid`](#fn-entropy-equilibrium-10) · [`prefix`](#fn-entropy-equilibrium-14) · [`bit`](#fn-entropy-equilibrium-15) · [`IncrementSampler` · fields](#fn-entropy-equilibrium-17) · [`IncrementSampler`](#fn-entropy-equilibrium-37) · [`check_increment`](#fn-entropy-equilibrium-62) · [`pair!`](#fn-entropy-equilibrium-76) · [`update_arms!`](#fn-entropy-equilibrium-83) · [`rotations!`](#fn-entropy-equilibrium-113) · [`resample_mask!`](#fn-entropy-equilibrium-132) · [`sample!`](#fn-entropy-equilibrium-174) · [`contribution`](#fn-entropy-equilibrium-191) · [`contribution → weight`](#fn-entropy-equilibrium-196) · [`contribution → f`](#fn-entropy-equilibrium-201) · [`contribution → ess`](#fn-entropy-equilibrium-205) · [`increment`](#fn-entropy-equilibrium-217) · [`weighted_histogram`](#fn-entropy-equilibrium-227) · [`wham`](#fn-entropy-equilibrium-260)

Here `l` is the target subsystem size and `k` counts swapped sites inside it. In this section `M` counts λ windows. The histogram axes are `k+1`, independent run and window.

<a id="fn-entropy-equilibrium-8"></a>

### `EquilibriumIncrement.window_grid`

Partition the arcsine square-root coordinate uniformly to place interior sampling points and reweighting boundaries.

```text
window_grid(l::Integer, M::Integer=ceil(Int, sqrt(l)))
```

| Parameter | Meaning |
| --- | --- |
| `l` | Positive number of sites in the target prefix. |
| `M` | Positive window count, defaulting to the ceiling of `sqrt(l)`. |

**Return value and side effects**<br>
Returns an ordered vector of `M` named tuples with fields `left`, `lambda` and `right`. Together the windows span zero to one.

[`src/entropy/equilibrium.jl · L8`](../src/entropy/equilibrium.jl#L8) · [中文](functions_cn.md#fn-entropy-equilibrium-8) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-10"></a>

### `window_grid → grid`

Local coordinate transform used by `window_grid`.

```text
grid(t)
```

| Parameter | Meaning |
| --- | --- |
| `t` | Coordinate between zero and the enclosing window count `M`. Integers locate edges and half-integers locate sampling points. |

**Return value and side effects**<br>
Returns the corresponding λ value `sinpi(t/(2M))^2`.

[`src/entropy/equilibrium.jl · L10`](../src/entropy/equilibrium.jl#L10) · [中文](functions_cn.md#fn-entropy-equilibrium-10) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-14"></a>

### `EquilibriumIncrement.prefix`

Build the bit mask for a prefix region.

```text
prefix(l)
```

| Parameter | Meaning |
| --- | --- |
| `l` | Prefix length from 0 to 64. |

**Return value and side effects**<br>
Returns a `UInt64` with its lowest `l` bits set. Length zero gives the empty mask.

[`src/entropy/equilibrium.jl · L14`](../src/entropy/equilibrium.jl#L14) · [中文](functions_cn.md#fn-entropy-equilibrium-14) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-15"></a>

### `EquilibriumIncrement.bit`

Construct a mask for a single site.

```text
bit(i)
```

| Parameter | Meaning |
| --- | --- |
| `i` | One-based site index up to 64. |

**Return value and side effects**<br>
Returns `UInt64(1) << (i-1)`.

[`src/entropy/equilibrium.jl · L15`](../src/entropy/equilibrium.jl#L15) · [中文](functions_cn.md#fn-entropy-equilibrium-15) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-17"></a>

### `EquilibriumIncrement.IncrementSampler` · fields

Store one equilibrium window and its lookup tables. A class with `u` forced swaps and `v` forced direct connections has index `1+u+(l+1)*v`.

```text
IncrementSampler(
    base::S, l::Int, lambda::Float64, mask::UInt64, rot::Matrix{UInt64},
    prior::Vector{Float64}, conditional::Matrix{Float64}, orbit::Vector{NTuple{3, Int}},
    mass::Vector{Float64}, weights::Vector{Float64})
```

| Field | Meaning |
| --- | --- |
| `base` | Underlying `SwapSampler` holding four arms, offsets and the generator. |
| `l` | Number of sites in the target prefix. |
| `lambda` | Interior sampling parameter of the current window, strictly between zero and one. |
| `mask` | Current `UInt64` subset mask. Set bits use crossed pairing. |
| `rot` | Endpoint masks by arm and allowed rotation. Shape `4 × N` on a ring or `4 × 1` on an open chain. |
| `prior` | Unnormalized shift weight `λ^u (1−λ)^v` by class. |
| `conditional` | Conditional swap-count distribution per class column. Row `k+1` represents `k` swapped sites. |
| `orbit` | Buffer of compatible triples containing two rotation column indices and a class index. |
| `mass` | Cumulative sampling weights in candidate order. |
| `weights` | Total weight of compatible shifts per class for the current sweep. |

**Object and usage**<br>
Constructs a mutable sampler. The model-based constructor initializes mutually consistent tables and buffers.

[`src/entropy/equilibrium.jl · L17`](../src/entropy/equilibrium.jl#L17) · [中文](functions_cn.md#fn-entropy-equilibrium-17) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-37"></a>

### `EquilibriumIncrement.IncrementSampler`

Initialize four projector arms and tabulate the binomial distribution of unconstrained sites at fixed λ.

```text
IncrementSampler(
    model, K, l::Integer, lambda::Real;
    periodic=false, rng=Random.default_rng(), initial=nothing)
```

| Parameter | Meaning |
| --- | --- |
| `model` | Projector `SSEModel` with `Ω>0` and at most 64 sites. |
| `K` | Positive even operator count per arm. |
| `l` | Target prefix length with `1 ≤ l ≤ model.L`. |
| `lambda` | Interior window parameter with `0 < lambda < 1`. Weights that underflow near either endpoint trigger an error. |
| `periodic` | Enumerate translations of a uniform ring if true. Off by default. |
| `rng` | Generator for this run, default `Random.default_rng()`. |
| `initial` | Pair of initial occupation vectors of length `model.L`. The default `nothing` draws them randomly. |

**Return value and side effects**<br>
Returns an `IncrementSampler`. It starts with the entire prefix swapped for `lambda ≥ 0.5`, otherwise with the empty subset.

[`src/entropy/equilibrium.jl · L37`](../src/entropy/equilibrium.jl#L37) · [中文](functions_cn.md#fn-entropy-equilibrium-37) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-62"></a>

### `EquilibriumIncrement.check_increment`

Check the swap subset, operators and caches on all four arms, and the shifted seam pairings.

```text
check_increment(s::IncrementSampler)
```

| Parameter | Meaning |
| --- | --- |
| `s` | The `IncrementSampler` to validate. |

**Return value and side effects**<br>
Returns `true` on success. An out-of-region mask, stale cache or incompatible wiring raises an error.

[`src/entropy/equilibrium.jl · L62`](../src/entropy/equilibrium.jl#L62) · [中文](functions_cn.md#fn-entropy-equilibrium-62) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-76"></a>

### `EquilibriumIncrement.pair!`

Sample a shared occupation for two newly paired seam segments. Their old values can differ, so each flip is decided separately.

```text
pair!(rng, a, b, x, y)
```

| Parameter | Meaning |
| --- | --- |
| `rng` | Random generator for the common occupation. |
| `a` | First projector arm of the new pair. |
| `b` | Second projector arm of the new pair. |
| `x` | Seam segment record from `ReplicaSwap.prepare!` for `a`, including the current bit and both candidate log weights. |
| `y` | Corresponding seam segment record for `b`. |

**Return value and side effects**<br>
Updates the affected segments and caches in place and returns `nothing`.

[`src/entropy/equilibrium.jl · L76`](../src/entropy/equilibrium.jl#L76) · [中文](functions_cn.md#fn-entropy-equilibrium-76) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-83"></a>

### `EquilibriumIncrement.update_arms!`

Update diagonal operators on all four arms, then refresh internal segments, seam pairing and occupations site by site. Inside the region, λ and the conditional weights determine the pairing.

```text
update_arms!(s)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Window sampler holding current shifts, mask and arms. |

**Return value and side effects**<br>
Updates the arms and `s.mask` in place and returns `nothing`.

[`src/entropy/equilibrium.jl · L83`](../src/entropy/equilibrium.jl#L83) · [中文](functions_cn.md#fn-entropy-equilibrium-83) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-113"></a>

### `EquilibriumIncrement.rotations!`

Pack the four seam configurations and generate masks under the allowed cyclic translations.

```text
rotations!(s)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Window sampler with current arms and the `rot` workspace. |

**Return value and side effects**<br>
Fills `s.rot` and returns `nothing`. The first column is unshifted and each subsequent column rotates one bit to the right.

[`src/entropy/equilibrium.jl · L113`](../src/entropy/equilibrium.jl#L113) · [中文](functions_cn.md#fn-entropy-equilibrium-113) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-132"></a>

### `EquilibriumIncrement.resample_mask!`

Hold the arms fixed and enumerate compatible pairs of replica shifts. Draw a pair by weight, then swap each unconstrained site independently with probability λ.

```text
resample_mask!(s)
```

| Parameter | Meaning |
| --- | --- |
| `s` | Current window sampler with rotation workspaces and precomputed weights. |

**Return value and side effects**<br>
Updates `s.base.shifts`, `s.mask` and candidate weight buffers. Returns total compatible weight and raises an error if it vanishes.

[`src/entropy/equilibrium.jl · L132`](../src/entropy/equilibrium.jl#L132) · [中文](functions_cn.md#fn-entropy-equilibrium-132) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-174"></a>

### `EquilibriumIncrement.sample!`

Sample one run in one window and average over compatible shifts and unconstrained bits to estimate the swap-count histogram.

```text
sample!(histogram, s::IncrementSampler, warmup, keep)
```

| Parameter | Meaning |
| --- | --- |
| `histogram` | Zero-initialized floating-point vector of length `s.l+1`. Entry `k+1` represents swap count `k`. |
| `s` | Mutable window sampler for this run. |
| `warmup` | Nonnegative count of sweeps to discard before measurement. |
| `keep` | Positive number of sweeps to average. |

**Return value and side effects**<br>
Advances and checks `s`, writes the normalized count distribution into `histogram` and returns that vector.

[`src/entropy/equilibrium.jl · L174`](../src/entropy/equilibrium.jl#L174) · [中文](functions_cn.md#fn-entropy-equilibrium-174) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-191"></a>

### `EquilibriumIncrement.contribution`

Reweight the same runs to both window edges to estimate the log partition-function difference. Jackknife both sides together to preserve their covariance.

```text
contribution(hist, g)
```

| Parameter | Meaning |
| --- | --- |
| `hist` | Nonnegative `(l+1) × R` matrix with a normalized swap-count distribution in each run column. |
| `g` | One `window_grid` entry containing `left`, `lambda` and `right`. |

**Return value and side effects**<br>
Returns the increment `S2 = log(Z_left/Z_right)`, standard error `se` and effective reweighting fractions `ess_left` and `ess_right`. With one run, `se` is `NaN`.

[`src/entropy/equilibrium.jl · L191`](../src/entropy/equilibrium.jl#L191) · [中文](functions_cn.md#fn-entropy-equilibrium-191) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-196"></a>

### `contribution → weight`

In `contribution`, compute the weight ratio from the sampled λ to one window boundary.

```text
weight(b, k)
```

| Parameter | Meaning |
| --- | --- |
| `b` | Target left or right boundary. |
| `k` | Number of swapped sites, from zero to `l`. |

**Return value and side effects**<br>
Returns `(b/λ)^k × ((1−b)/(1−λ))^(l−k)`. A zero exponent gives a factor of one.

[`src/entropy/equilibrium.jl · L196`](../src/entropy/equilibrium.jl#L196) · [中文](functions_cn.md#fn-entropy-equilibrium-196) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-201"></a>

### `contribution → f`

In `contribution`, evaluate a log ratio for the full sample or a jackknife omission.

```text
f(x, y)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Sum reweighted to the left edge. |
| `y` | Sum over the same runs reweighted to the right edge. |

**Return value and side effects**<br>
Returns `log(x) − log(y)`. Either input being nonpositive raises a histogram-overlap error.

[`src/entropy/equilibrium.jl · L201`](../src/entropy/equilibrium.jl#L201) · [中文](functions_cn.md#fn-entropy-equilibrium-201) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-205"></a>

### `contribution → ess`

In `contribution`, estimate the effective reweighting fraction under the marginal swap-count distribution.

```text
ess(w)
```

| Parameter | Meaning |
| --- | --- |
| `w` | Vector of weight ratios to one edge in swap-count order `0:l`. |

**Return value and side effects**<br>
Returns `E[w]²/E[w²]`. This measures weight concentration and omits within-run autocorrelation.

[`src/entropy/equilibrium.jl · L205`](../src/entropy/equilibrium.jl#L205) · [中文](functions_cn.md#fn-entropy-equilibrium-205) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-217"></a>

### `EquilibriumIncrement.increment`

Sum independent log increments so adjacent boundaries cancel, yielding the target entropy.

```text
increment(hist::AbstractArray{<:Real, 3})
```

| Parameter | Meaning |
| --- | --- |
| `hist` | Array of shape `(l+1) × R × M`. Entry `hist[k+1,r,j]` is the normalized probability of count `k` in run `r` of window `j`. Requires `l ≥ 1`, `R ≥ 2` and `M ≥ 1`. |

**Return value and side effects**<br>
Returns total `S2`, the square root of the summed window variances as `se`, the smallest `min_ess_fraction` across window edges and per-window `rows`.

[`src/entropy/equilibrium.jl · L217`](../src/entropy/equilibrium.jl#L217) · [中文](functions_cn.md#fn-entropy-equilibrium-217) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-227"></a>

### `EquilibriumIncrement.weighted_histogram`

Use weighted histogram analysis (WHAM) to solve jointly for relative window normalizations, anchored at zero swaps.

```text
weighted_histogram(H;tol=2e-13, maxiter=10000)
```

| Parameter | Meaning |
| --- | --- |
| `H` | Window-averaged `(l+1) × M` histograms, one normalized column per window. Both endpoint counts zero and `l` must have positive pooled weight. |
| `tol` | Tolerance on the largest absolute change in log normalization across windows, default `2e-13`. |
| `maxiter` | Iteration limit, default 10,000. |

**Return value and side effects**<br>
Returns entropy `S2` and iteration count `it` on convergence. Missing endpoint support or exceeding the iteration limit raises an error.

[`src/entropy/equilibrium.jl · L227`](../src/entropy/equilibrium.jl#L227) · [中文](functions_cn.md#fn-entropy-equilibrium-227) · [↑ Section](#equilibrium) · [↑ Contents](#index)

<a id="fn-entropy-equilibrium-260"></a>

### `EquilibriumIncrement.wham`

Fit all histograms jointly. Omit one run in one window at a time and refit every window for the error estimate.

```text
wham(hist::AbstractArray{<:Real, 3})
```

| Parameter | Meaning |
| --- | --- |
| `hist` | Nonnegative `(l+1) × R × M` array normalized per run, indexed by count, run and window. Requires `l ≥ 1`, `R ≥ 2` and `M ≥ 1`, with equal run counts across windows. |

**Return value and side effects**<br>
Returns the joint estimate `S2`, combined window jackknife error `se` and the full-data iteration count `iterations`.

[`src/entropy/equilibrium.jl · L260`](../src/entropy/equilibrium.jl#L260) · [中文](functions_cn.md#fn-entropy-equilibrium-260) · [↑ Section](#equilibrium) · [↑ Contents](#index)

## Script appendices

The functions below belong to standalone scripts. `using RydbergQMC` imports only the package exports. Local helpers such as `energy` in the examples and `med` in the benchmark run inside their enclosing functions.

<a id="examples"></a>

## 22 · Example scripts

[↑ Contents](#index) · [中文](functions_cn.md#examples)

[`entropy_example`](#fn-examples-entropy-5) · [`finite_example`](#fn-examples-finitet_example-5) · [`finite_example → energy`](#fn-examples-finitet_example-14) · [`report`](#fn-examples-report-4) · [`save_trace`](#fn-examples-report-9) · [`save_trace → x`](#fn-examples-report-30) · [`save_trace → y`](#fn-examples-report-31) · [`square_example`](#fn-examples-square-4) · [`square_example → pair`](#fn-examples-square-9) · [`zero_example`](#fn-examples-zerot_example-5) · [`zero_example → energy`](#fn-examples-zerot_example-14) · [`connected_stderr`](#fn-examples-observations-5) · [`connected_stderr → omitted_means`](#fn-examples-observations-11) · [`observations_example`](#fn-examples-observations-49) · [`observations_example → observe`](#fn-examples-observations-72) · [`observations_example → energy`](#fn-examples-observations-85) · [`pair_reference`](#fn-examples-observations-27) · [`save_observation_csv`](#fn-examples-observations-124) · [`save_observation_plot`](#fn-examples-observation_plot-4)

<a id="fn-examples-entropy-5"></a>

### `entropy_example`

Example script for dynamic SWAP on an eight-site uniform ring. Couplings use the shortest distance around the ring and the seed is 311280000.

```text
entropy_example()
```

Takes no arguments.

**Return value and side effects**<br>
Prints the power, method, entropy and error for cuts from zero to half the ring, and round trips per run. Returns the complete `renyi2_entropy` result.

[`examples/entropy.jl · L5`](../examples/entropy.jl#L5) · [中文](functions_cn.md#fn-examples-entropy-5) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-finitet_example-5"></a>

### `finite_example`

Run the finite-temperature SSE example on 11 open-chain sites and compare energy with exact diagonalization at `β=0.7`.

```text
finite_example(seed=114514)
```

| Parameter | Meaning |
| --- | --- |
| `seed` | Seed for `Xoshiro`, default 114514. |

**Return value and side effects**<br>
Prints peak expansion order and statistics for energy and excitation density. Script flags `--plot` and `--csv` enable SVG and CSV output respectively. Returns `nothing`.

[`examples/finiteT_example.jl · L5`](../examples/finiteT_example.jl#L5) · [中文](functions_cn.md#fn-examples-finitet_example-5) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-finitet_example-14"></a>

### `finite_example → energy`

Local transform in the thermal example for block statistics and the running energy curve.

```text
energy(n)
```

| Parameter | Meaning |
| --- | --- |
| `n` | Mean expansion order of the current sample set. |

**Return value and side effects**<br>
Returns the total energy `model.shift − n/β` using the enclosing model and inverse temperature.

[`examples/finiteT_example.jl · L14`](../examples/finiteT_example.jl#L14) · [中文](functions_cn.md#fn-examples-finitet_example-14) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-report-4"></a>

### `report`

Print one line of statistics in the example scripts’ `ExampleReporting` module.

```text
report(label, stats)
```

| Parameter | Meaning |
| --- | --- |
| `label` | Observable name printed at the start of the line. |
| `stats` | Statistics with `estimate`, `stderr`, `tau_int` and `ess`, typically from `block_stats`. |

**Return value and side effects**<br>
Writes the rounded estimate, standard error, integrated autocorrelation time and effective sample count to standard output. Returns `nothing`.

[`examples/report.jl · L4`](../examples/report.jl#L4) · [中文](functions_cn.md#fn-examples-report-4) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-report-9"></a>

### `save_trace`

Save counts and running energies and draw a convergence curve with an ED reference line according to the example script flags.

```text
save_trace(name, counts, transform, ed, blocksize)
```

| Parameter | Meaning |
| --- | --- |
| `name` | Output filename stem. The projector example uses `zeroT` and the thermal example uses `finiteT`. |
| `counts` | Chronological vector of retained counts after warmup. |
| `transform` | Function mapping the cumulative mean count to total energy. |
| `ed` | Reference total energy from exact diagonalization. |
| `blocksize` | Spacing between plotted points in retained samples. Use a value from one through the sample count when plotting. |

**Return value and side effects**<br>
Writes a per-sample CSV for `--csv` and an SVG for `--plot` in the project’s `results/` directory, replacing files of the same name. Returns `nothing`.

[`examples/report.jl · L9`](../examples/report.jl#L9) · [中文](functions_cn.md#fn-examples-report-9) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-report-30"></a>

### `save_trace → x`

Local plotting helper mapping a retained sample count to the SVG horizontal coordinate.

```text
x(i)
```

| Parameter | Meaning |
| --- | --- |
| `i` | Cumulative sample count or tick position along the horizontal axis. |

**Return value and side effects**<br>
Returns the horizontal coordinate. Zero and the last plotted sample map to 104 and 842 respectively.

[`examples/report.jl · L30`](../examples/report.jl#L30) · [中文](functions_cn.md#fn-examples-report-30) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-report-31"></a>

### `save_trace → y`

Local plotting helper mapping an energy to the SVG vertical coordinate using the padded energy range.

```text
y(e)
```

| Parameter | Meaning |
| --- | --- |
| `e` | Energy of a curve point, reference line or vertical tick. |

**Return value and side effects**<br>
Returns the vertical coordinate, which decreases as energy increases.

[`examples/report.jl · L31`](../examples/report.jl#L31) · [中文](functions_cn.md#fn-examples-report-31) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-square-4"></a>

### `square_example`

Compare full projector lengths 4, 16 and 64 on a 2 × 2 open array in the square-lattice example.

```text
square_example()
```

Takes no arguments.

**Return value and side effects**<br>
Prints boundary energy, midpoint density and the joint occupation of opposite corners with their standard errors, followed by the ED ground-state energy. Returns `nothing`.

[`examples/square.jl · L4`](../examples/square.jl#L4) · [中文](functions_cn.md#fn-examples-square-4) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-square-9"></a>

### `square_example → pair`

Local observable in the square example that reuses a chain-specific buffer to reconstruct the projector midpoint.

```text
pair(c)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Current projector `Cell` with midpoint at `c.M÷2`. |

**Return value and side effects**<br>
Returns true if both sites 1 and 4 are occupied. The sample mean estimates `⟨n₁n₄⟩` before subtracting the product of the one-site means.

[`examples/square.jl · L9`](../examples/square.jl#L9) · [中文](functions_cn.md#fn-examples-square-9) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-zerot_example-5"></a>

### `zero_example`

Run the zero-temperature example on an 11-site open chain with full projector length 1400 and compare two energy estimators with the ED ground state.

```text
zero_example(seed=114514)
```

| Parameter | Meaning |
| --- | --- |
| `seed` | Seed for `Xoshiro`, default 114514. |

**Return value and side effects**<br>
Prints statistics for count-based energy, midpoint density and boundary energy. Script flags `--plot` and `--csv` enable SVG and CSV output respectively. Returns `nothing`.

[`examples/zeroT_example.jl · L5`](../examples/zeroT_example.jl#L5) · [中文](functions_cn.md#fn-examples-zerot_example-5) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-zerot_example-14"></a>

### `zero_example → energy`

Local transform in the projector example. Average the count of single-site identity operators before applying the nonlinear energy formula.

```text
energy(m)
```

| Parameter | Meaning |
| --- | --- |
| `m` | Mean `site_identity_count` over the current samples, with `0 < m ≤ K`. |

**Return value and side effects**<br>
Returns the total energy from `projector_energy` using the enclosing model and full length `K`.

[`examples/zeroT_example.jl · L14`](../examples/zeroT_example.jl#L14) · [中文](functions_cn.md#fn-examples-zerot_example-14) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-5"></a>

### `connected_stderr`

Estimate the standard error of the connected correlation `Cᵢⱼ = ⟨nᵢnⱼ⟩ − ⟨nᵢ⟩⟨nⱼ⟩` by omitting the same block from all three correlated measurements.

```text
connected_stderr(samples, i, j, blocksize)
```

| Parameter | Meaning |
| --- | --- |
| `samples` | Raw occupation samples with aligned fields `n_i` and `n_in_j` of shape `Niter × L` and `Niter × L × L`. |
| `i` | First site index in `1:L`. |
| `j` | Second site index in `1:L`. |
| `blocksize` | Positive integer number of consecutive samples per block. Match the online block size and keep at least two full blocks. |

**Return value and side effects**<br>
Drops the incomplete tail and returns the delete-one-block jackknife standard error of `Cᵢⱼ`. The built-in `stats.stderr.n_in_j[i,j]` describes the unconnected moment `⟨nᵢnⱼ⟩` alone.

[`examples/observations.jl · L5`](../examples/observations.jl#L5) · [中文](functions_cn.md#fn-examples-observations-5) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-11"></a>

### `connected_stderr → omitted_means`

Local helper in `connected_stderr` that computes leave-one-block-out means of one observable from block sums.

```text
omitted_means(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Chronological scalar trace for one site or site pair. Full blocks span the first `used` entries. |

**Return value and side effects**<br>
Returns a vector of length `nblocks`. Entry `k` is the mean after deleting block `k`.

[`examples/observations.jl · L11`](../examples/observations.jl#L11) · [中文](functions_cn.md#fn-examples-observations-11) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-49"></a>

### `observations_example`

Demonstrate `:stats`, `:both` and `:samples` on a seven-site open chain. Replay the projector trajectory with the same seed to check one site trace.

```text
observations_example(seed=2026)
```

| Parameter | Meaning |
| --- | --- |
| `seed` | Seed for the thermal `Xoshiro` generator, default 2026. The projector chain uses `seed + 1`. |

**Return value and side effects**<br>
Prints energies and ED references for both ensembles, density, site occupations, correlations and block errors. Compares two finite projection lengths. Returns `(; thermal, run, C)` containing the thermal result with diagnostics, the projector result and the connected correlation matrix at the projector midpoint.

[`examples/observations.jl · L49`](../examples/observations.jl#L49) · [中文](functions_cn.md#fn-examples-observations-49) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-72"></a>

### `observations_example → observe`

Local projector callback combining an operator count with midpoint occupation measurements in one named tuple.

```text
observe(c)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Read-only `Cell` borrowed from the current projector chain. |

**Return value and side effects**<br>
Returns `m`, `n`, `n_i` and `n_in_j` for the single-site identity count, mean excitation density, site occupations and unconnected pair products.

[`examples/observations.jl · L72`](../examples/observations.jl#L72) · [中文](functions_cn.md#fn-examples-observations-72) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-85"></a>

### `observations_example → energy`

Local energy transform used by `block_stats` in the observations example, recomputed after each block omission.

```text
energy(m)
```

| Parameter | Meaning |
| --- | --- |
| `m` | Mean single-site identity count over all complete blocks or a leave-one-block-out subset, with `0 < m ≤ params.M`. |

**Return value and side effects**<br>
Returns total energy via `projector_energy` using the enclosing model and full projector length `params.M`.

[`examples/observations.jl · L85`](../examples/observations.jl#L85) · [中文](functions_cn.md#fn-examples-observations-85) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-27"></a>

### `pair_reference`

Use a dense matrix on a small system to evaluate one pair at the exact projector midpoint or in the ground state.

```text
pair_reference(lat, model, i, j; M=nothing)
```

| Parameter | Meaning |
| --- | --- |
| `lat` | Lattice defining the Hamiltonian, with at most 12 sites. |
| `model` | An `SSEModel` with the same interaction matrix as `lat`. The calculation uses the SSE flip sign and `model.shift`. |
| `i` | First site index in `1:lat.L`. |
| `j` | Second site index in `1:lat.L`. |
| `M` | Default `nothing` selects a lowest-energy eigenstate. A positive even full length projects an equal-amplitude state for `M÷2` steps. |

**Return value and side effects**<br>
Returns `(; ni, nj, Q, C)` with the two marginal excitation probabilities, the joint probability and the connected correlation.

[`examples/observations.jl · L27`](../examples/observations.jl#L27) · [中文](functions_cn.md#fn-examples-observations-27) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observations-124"></a>

### `save_observation_csv`

Export the site and pair estimates from the observations example as two tables.

```text
save_observation_csv(result, dir)
```

| Parameter | Meaning |
| --- | --- |
| `result` | Result of `observations_example()`, including the projector traces needed for paired block omissions. |
| `dir` | Output directory, created if needed. |

**Return value and side effects**<br>
Writes or replaces `sites.csv` for both ensembles and `pairs.csv` for the projector midpoint, including separate errors on the joint and connected moments. Returns the paths `(; sites, pairs)`.

[`examples/observations.jl · L124`](../examples/observations.jl#L124) · [中文](functions_cn.md#fn-examples-observations-124) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="fn-examples-observation_plot-4"></a>

### `save_observation_plot`

Plot the seven-site excitation profiles and the connected correlation matrix at the projector midpoint side by side.

```text
save_observation_plot(result, path)
```

| Parameter | Meaning |
| --- | --- |
| `result` | Output of `observations_example()`. The labels use the example settings `β=2` and `M=256`. |
| `path` | Destination path for the SVG file. |

**Return value and side effects**<br>
Creates the parent directory, writes or replaces the figure and returns `path`. Error bars show one block standard error. The matrix color scale runs from `−0.25` to `0.25`.

[`examples/observation_plot.jl · L4`](../examples/observation_plot.jl#L4) · [中文](functions_cn.md#fn-examples-observation_plot-4) · [↑ Section](#examples) · [↑ Contents](#index)

<a id="bench"></a>

## 23 · Benchmark and validation scripts

[↑ Contents](#index) · [中文](functions_cn.md#bench)

[`include`](#fn-benchmark-benchmarks-17) · [`read_count`](#fn-benchmark-benchmarks-22) · [`measure`](#fn-benchmark-benchmarks-23) · [`measure → med`](#fn-benchmark-benchmarks-34) · [`benchmark`](#fn-benchmark-benchmarks-39) · [`validate`](#fn-benchmark-validate-5) · [`validate → transform`](#fn-benchmark-validate-13)

<a id="fn-benchmark-benchmarks-17"></a>

### `include`

Defined dynamically inside the separate `ThermalAPI` and `ProjectorAPI` modules only when a baseline source path is supplied to the benchmark script.

```text
include(p)
```

| Parameter | Meaning |
| --- | --- |
| `p` | Path of a Julia source file requested by the baseline entry script. |

**Return value and side effects**<br>
Evaluates the file in the corresponding module via `Base.include` and returns the last expression’s value.

[`benchmark/benchmarks.jl · L17`](../benchmark/benchmarks.jl#L17) · [中文](functions_cn.md#fn-benchmark-benchmarks-17) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-benchmarks-22"></a>

### `read_count`

Lightweight measurement callback in the performance benchmark that reads the cached count.

```text
read_count(c)
```

| Parameter | Meaning |
| --- | --- |
| `c` | Current thermal or projector SSE configuration. |

**Return value and side effects**<br>
Returns `c.n`, the thermal expansion order or the projector count of single-site identity operators.

[`benchmark/benchmarks.jl · L22`](../benchmark/benchmarks.jl#L22) · [中文](functions_cn.md#fn-benchmark-benchmarks-22) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-benchmarks-23"></a>

### `measure`

Warm up the benchmark with 10 steps before timing repeated runs. Collect garbage and reset the random seed before each timed run.

```text
measure(label, f)
```

| Parameter | Meaning |
| --- | --- |
| `label` | Test name printed in the output. |
| `f` | Function accepting a step count and returning that many finite values. |

**Return value and side effects**<br>
Uses the script’s `STEPS` and `REPEATS` to print median microseconds per sweep and median bytes allocated per run. Returns `nothing`.

[`benchmark/benchmarks.jl · L23`](../benchmark/benchmarks.jl#L23) · [中文](functions_cn.md#fn-benchmark-benchmarks-23) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-benchmarks-34"></a>

### `measure → med`

Local helper in the timing function selecting the middle order statistic.

```text
med(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Nonempty vector of elapsed times or allocated byte counts. |

**Return value and side effects**<br>
Returns sorted entry `cld(length(x),2)`. For an even sample count this is the lower of the two middle values.

[`benchmark/benchmarks.jl · L34`](../benchmark/benchmarks.jl#L34) · [中文](functions_cn.md#fn-benchmark-benchmarks-34) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-benchmarks-39"></a>

### `benchmark`

Script entry point benchmarking thermal and projector SSE on an 11-site open chain. Optional positional script arguments specify steps, repetitions and the baseline source root. The first two default to 1000 and 5.

```text
benchmark()
```

Takes no arguments.

**Return value and side effects**<br>
Prints Julia environment details, thread count and both sets of benchmark results. Returns `nothing`. Loading the script runs it immediately.

[`benchmark/benchmarks.jl · L39`](../benchmark/benchmarks.jl#L39) · [中文](functions_cn.md#fn-benchmark-benchmarks-39) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-validate-5"></a>

### `validate`

Validation script running four independent chains on 11 open-chain sites, comparing energy with exact diagonalization and checking the error at several block sizes.

```text
validate(projector)
```

| Parameter | Meaning |
| --- | --- |
| `projector` | Boolean selecting zero-temperature projection when true or thermal SSE at inverse temperature 0.7 when false. |

**Return value and side effects**<br>
Prints per-run energy, standard errors at three block sizes, density and its error, then the four-run energy mean and between-run error. Returns `nothing`. Loading the script sets BLAS to one thread and runs both modes.

[`benchmark/validate.jl · L5`](../benchmark/validate.jl#L5) · [中文](functions_cn.md#fn-benchmark-validate-5) · [↑ Section](#bench) · [↑ Contents](#index)

<a id="fn-benchmark-validate-13"></a>

### `validate → transform`

Local function supplying the energy transform to `block_stats` for the selected validation mode.

```text
transform(x)
```

| Parameter | Meaning |
| --- | --- |
| `x` | Positive mean single-site identity count for projection, or mean expansion order for thermal sampling. |

**Return value and side effects**<br>
Returns total energy via `projector_energy` or `finite_energy` according to the `projector` switch.

[`benchmark/validate.jl · L13`](../benchmark/validate.jl#L13) · [中文](functions_cn.md#fn-benchmark-validate-13) · [↑ Section](#bench) · [↑ Contents](#index)
