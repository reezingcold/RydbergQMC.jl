# Interaction matrix and multithreaded Monte Carlo sampling for a 1D Rydberg atom chain

This example uses a seven-atom chain with open boundaries. First, compute the total energy using finite-temperature stochastic series expansion (SSE) and zero-temperature projector SSE, then compare both results with exact diagonalization (ED). Next, run eight independent Monte Carlo chains on four Julia threads to measure the excitation probability at each site and the full connected correlation matrix.

In a terminal, change to the project root, which contains `Project.toml`. If the project is on your Desktop, run `cd ~/Desktop/RydbergQMC`. The following command **runs the entire example** directly from this document without creating a separate script.

````sh
awk '/^```julia$/ {emit=1; next} /^```$/ {emit=0} emit' doc/example_en.md |
    julia --project=. --threads=4 -
````

To experiment as you read, start Julia with `julia --project=. --threads=4` from the project root and paste the Julia code blocks in order. You can also save the blocks in order as `chain.jl` and run `julia --project=. -t 4 chain.jl`. All examples use only this project and the Julia standard library.

## 1. Define the interaction matrix

The atoms are spaced a distance $a$ apart, and site numbering starts at 1. Set $\Omega=1$, $R_b/a=1.4$, and $\delta/\Omega=2$. With these parameters, the seven sites accommodate a period-2 density pattern with peaks at both ends. The Hamiltonian is

$$
H=\frac{\Omega}{2}\sum_i\sigma_i^x-\delta\sum_i n_i+
  \sum_{i\textless j}V_{ij}n_i n_j,\qquad
V_{ij}=\Omega\left(\frac{R_b/a}{|i-j|}\right)^6\quad(i\ne j).
$$

Start with a real symmetric matrix `V`. Set its diagonal to zero and pass the detuning $\delta$ to the model separately. Include every pair of atoms. The two end sites are $6a$ apart.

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

The nearest-neighbor interaction `V[1,2]` is approximately 7.529536. The next-nearest-neighbor interaction `V[1,3]` is 1/64 of that value. If you already have an interaction matrix, substitute it for `V` above and set `N = size(V, 1)`. For a custom geometry, skip the two lines involving `lat_auto` below.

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

`add_bond!` registers an undirected bond and updates both the adjacency and interaction matrices. Add each pair only once. This chain should have $7\times6/2=21$ bonds. Editing `lat.M_int` alone would leave these records inconsistent.

For a uniformly spaced open chain, you can use the built-in constructor directly. **Its second argument is the nearest-neighbor interaction energy `Vnn`.** The following check verifies that both methods produce the same interaction matrix.

```julia
lat_auto = rydberg_chain_obc(N, Vnn)
@assert lat_auto.M_int ≈ lat.M_int

model = SSEModel(lat; Ω=Ω, δ=δ, ϵ=0.01)
@show model.shift
```

`ϵ` controls the SSE bond weights, and `model.shift` is the energy shift introduced by the operator decomposition. The library functions used below recover the physical energy. Rebuild the model whenever you change `V`, $\Omega$, $\delta$, or `ϵ`. If you change `V`, first rebuild the lattice from the new matrix.

## 2. Run a single chain at finite temperature

Set $\beta\Omega=2$. Each sweep updates the operator string and the line clusters. Discard the first 4,000 sweeps, then record one sample per sweep until you have 16,000 samples. The total number of sweeps is `warmup + Niter * thin`. For example, `thin=2` records one sample every two sweeps while keeping the same number of samples.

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

Each row of `thermal.data` holds one retained sample. The first column gives the expansion order and the second gives the excitation density averaged over the chain. `finite_energy` uses the mean expansion order to compute the total internal energy $E_\beta=S-\langle n_{\rm op}\rangle/\beta$. `block_stats` groups consecutive samples into blocks of 500 and estimates the standard error with a delete-one-block jackknife.

Here `M` is the **upper limit on the expansion order**. With `cutoff=:error`, the sampler raises an error if the peak order after warmup reaches `0.95 * M`. If that happens, try increasing `M` to 512 and run again. Even when this check passes, compare results at different values of `M`. To lower the temperature, increase $\beta$ and recheck the cutoff.

## 3. Switch to zero-temperature projection

At zero temperature, `M=K` specifies the **full length of the projector string**. It must be a positive even integer, with `K÷2` operators on either side of the midpoint. This example starts at `K=1084`. The factor of 12 below simply sets the starting length for this example. In a production run, double `K` and check that the energy, densities, and correlations all remain stable.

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

- `boundary_energy` measures the total energy at the left end of the projector string. You can average these measurements directly.
- `site_identity_count` counts single-site identity operators. Keep samples with a zero count. **Average the counts before calling `projector_energy`.** The `transform` function recomputes this nonlinear estimator each time the jackknife leaves out a block.
- `density` measures the mean excitation density across the chain at the midpoint of the projector string. The next section measures each site separately.

Both energy estimates come from the same Monte Carlo chain. Their expectation values can differ slightly at finite `K`. For small systems, use the built-in dense ED routine to check the total energy at both temperatures.

```julia
if N <= 12
    @show exact_energy(lat, Ω, δ; β=β)
    @show exact_energy(lat, Ω, δ)
end
```

## 4. Measure site occupations and correlations

Let $x_i$ be the occupation of atom $i$ on the current time slice. Its value is either 0 or 1. We want to compute

$$
Q_{ij}=\langle x_i x_j\rangle,\qquad
\rho_i=Q_{ii}=\langle n_i\rangle,\qquad
C_{ij}=Q_{ij}-\rho_i\rho_j.
$$

### Measure all sites in one call

For one chain, the [measurement tutorial](observations_en.md#connected) estimates connected correlation errors by omitting matched blocks. Section 6 below covers multiple independent chains.

`occupation_observables(c)` reads the occupations once per retained sample, from the initial slice at finite temperature or the projector midpoint at zero temperature. It returns a named tuple with the spatial average `n`, vector `n_i` and unconnected product matrix `n_in_j`. Ask for `output=:stats` to accumulate statistics online and avoid storing all `Niter` matrices.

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

`std` measures the spread of single observations. `stderr` estimates the uncertainty of the mean from the block means. `tau_int` is the integrated autocorrelation time in retained-sample intervals, and `ess` is the effective sample count. Each field has the same structure as one measurement.

With the seed above on Julia 1.13.0, site 1 has an estimated excitation probability of 0.9381. The standard deviation of individual measurements is about 0.241, while the standard error of the mean is about 0.00383. For this site, the 16,000 correlated measurements correspond to about 3,964 effective samples.

`obs.stderr.n_in_j[1,2]` is the standard error of $Q_{12}$. To estimate the error of $C_{12}$, we also need the covariance with the densities. Section 6 recomputes the means of both the occupations and their products after leaving out one entire chain at a time.

### Select observables and keep the samples

Pass `n` (equivalent to `density`), `n_i` or `n_in_j` directly to measure just one quantity. For one site or one pair, use `c -> n_i(c, 1)` or `c -> n_in_j(c, 1, 2)`. A single callback can return a real scalar, a vector, a matrix or a nested named tuple of these. A tuple or vector **of functions**, as in Sections 2 and 3, still requires a scalar from each function.

```julia
selected = finite_temperature_sse(
    model, β, pT, c -> (sites=n_i(c), pair=n_in_j(c, 1, 2));
    rng=Xoshiro(104), cutoff=:error, output=:both, blocksize=500, return_info=true
)
@show size(selected.data.samples.sites) selected.data.samples.pair[1]
@show selected.data.stats.mean.sites selected.data.stats.stderr.pair
```

The default `output=:samples` keeps raw `Float64` values with the sample index first. The shapes for `n`, `n_i` and `n_in_j` are `(Niter,)`, `(Niter, N)` and `(Niter, N, N)`. A named tuple preserves the field names. `output=:both` returns `samples` and `stats` together. With `return_info=true` both live under `.data`.

The two modes that compute statistics use `blocksize=isqrt(params.Niter)` by default. Choose a positive block length that leaves at least two complete blocks. Only complete blocks contribute to statistics. The raw samples still include the final partial block. Here `blocksize=500` gives 32 full blocks.

### Measure energy and occupations on the same chain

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

Here `β=Inf` selects `zero_temperature_sse`. The callback reads the cell `c` after warmup at the interval set by `thin`. Nesting `occupation_observables(c)` under `occ` keeps energy and occupations from the same measurements together.

## 5. Run independent chains on multiple threads

Each sweep of a Monte Carlo chain depends on the state left by the previous sweep. Distribute **independent Markov chains** across threads and let each chain warm up separately. Deriving the random seed from the chain index keeps the seeds independent of thread scheduling.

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

`--threads=4` sets the number of worker threads when Julia starts. `nchains=8` sets the number of independent chains. The two numbers can differ. Here we retain $8\times16\,000=128\,000$ samples at each temperature. The threads share read-only access to `model` and the parameters. Each chain has its own random number generator, sampler, online statistics, and output slot `results[r]`. Avoid concurrent calls to `push!` on a shared array, and leave the model tables unchanged during sampling.

## 6. Combine results and estimate uncertainties

Each chain contributes the same number of samples in complete blocks, so we weight all chains equally. **Pool the first and second moments before computing connected correlations.** To estimate the standard error of $C_{ij}$, leave out one entire chain at a time and recompute the densities and their product. This preserves the correlations between observables measured in the same sweep.

```julia
function observables(rho, Q)
    return (; rho, C=Q - rho * rho')
end

# Each element of xs is a vector or matrix recomputed with one chain left out.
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

At zero temperature, `result0.rho[i]` gives the excitation probability of atom `i` and `result0.C[i,j]` gives the connected correlation between sites `i` and `j`. Use `display(result0.C)` to view the full matrix. `resultT` has the same fields. All energies are totals for the entire chain. For the energy per atom, divide both the estimate and its standard error by `N`.

## 7. Check your results

The table shows the combined results from eight chains using the fixed seeds above and Julia 1.13.0. The standard error comes from the variation across chains. The single-chain examples use different seeds. Random sequences can vary across Julia versions.

| Simulation | QMC total energy | Standard error | ED total energy |
|---|---:|---:|---:|
| Finite temperature, $\beta\Omega=2$ | −7.81548 | 0.04348 | −7.86930 |
| Zero-temperature projection, $K=1084$ | −8.25121 | 0.01943 | −8.22376 |

Both total energies agree with ED within two standard errors. In the single-chain finite-temperature example, `thermal.peak_count` was 148, below the cutoff of 256.

- **Check the period.** At zero temperature, expect clear density peaks at sites 1, 3, 5, and 7. The code keeps the raw site estimates without enforcing reflection symmetry. Differences between mirror sites can help reveal sampling problems.
- **Check the parallel run.** Change only `--threads=4` to `--threads=1` in the opening command. Keep the chain count, seeds, and software versions fixed. Compare the individual chain energies and the combined results.
- **Check convergence.** Increase the warmup length and try different initial states. Increase `M` at finite temperature and `K` at zero temperature. For a single chain, compare standard errors at `blocksize` values of 250, 500, and 1000. The standard error across chains measures only the variation between chains. Check separately for cutoff or projection bias common to all chains.
- **Switch to period 3.** In Section 1, set `Rb_over_a` to `2.2` and `δ` to `2.5 * Ω`. In Section 2, set `M` in `pT` to `2048`, then rerun the example from the beginning. The stronger interactions make the original cutoff of 256 too small. In this example, the finite-temperature single-chain run reached a peak order of 1538. At zero temperature, `K` increased to 16568 with `model.shift`, and the density peaks shifted to sites 1, 4, and 7. After changing parameters, check convergence with respect to the cutoff and projection length, especially for weak correlations.

See the [English guide](guide.en.md) for derivations, the [function reference](functions_en.md) for arguments, and the [measurement script](../examples/observations.jl) for more examples. To save counts from a single chain or plot the running energy estimate, see the [finite-temperature script](../examples/finiteT_example.jl) and the [zero-temperature script](../examples/zeroT_example.jl).
