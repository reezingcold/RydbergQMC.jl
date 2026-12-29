# Second Rényi entanglement entropy

[中文](entropy_cn.md) · [Runnable eight-site example](../examples/entropy.jl)

Start Julia in the project directory with `julia --project=. -t 4`. Given an `SSEModel`, call `renyi2_entropy(model)` to measure the zero-temperature entropy of the first half of the chain. The result is a named tuple. Entropies use the natural logarithm and are reported in nats.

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

- Both `A=4` and `A=1:4` select the first four sites. Use `A=[4]` for site 4 alone. Disconnected regions such as `A=[1,3,5]` are allowed.
- With `profile=true`, sites are added in the supplied order. Here `r.curve[1]` is the empty set and `r.curve[5]` is the requested region. The default `profile=false` returns the target estimate with `r.curve === nothing`.
- `K` is the power in the projected ket `(S I − H)^K|+⟩`, where S is `model.shift`. It is the full length of one endpoint string and the length of one arm in replica sampling. The four arms together contain 4K operators. K must be positive and even. The default `2ceil(Int,12model.shift)` comes from the ring benchmark. Use `renyi2_entropy(model, K, A)` to supply a value. Increase K to check convergence.
- Keep `periodic=false` for open chains. For a ring, include the wraparound couplings in the model and set `periodic=true` to enable translation symmetry. The code checks the matrix. If a custom region requires relabeling, the replica samplers disable cyclic shifts when the new ordering no longer preserves them.

## Estimators

| method | Purpose | Sampling cost |
|---|---|---|
| `:dynamic` | Dynamic SWAP, the default | One set of trajectories covers all prefixes. For N ≤ 64, it jointly samples arm permutations and allowed translations by default. Choose `enhanced=false` for the basic kernel |
| `:swap` | Fixed SWAP with the ratio trick | Independent runs at each length estimate consecutive partition function ratios |
| `:equilibrium` | Equilibrium Increment | Each cut uses independent windows, by default `ceil(Int,sqrt(l))` of them. Set `windows` or use `reweight=:wham` for a joint histogram estimate |
| `:endpoint` | Cross-contractions of four distinct endpoint chains | All cuts reuse endpoints. At least four independent chains are needed, five for a jackknife error |

```julia
K = 600
for method in (:dynamic, :swap, :equilibrium, :endpoint)
    x = renyi2_entropy(model, K, 4; method, runs=8, warmup=1000, keep=4000, seed=71)
    @show method x.S2 x.stderr x.status
end
```

This short example uses fewer sweeps than the defaults of 8 runs, 8,000 warmup sweeps and 48,000 retained sweeps per chain. Equilibrium Increment defaults to 12,000 retained sweeps per window. Counts apply separately in every sector or window. Sampling uses available Julia threads by default. Set `threaded=false` for serial execution. An explicit integer `seed` makes each chain's random stream independent of the thread schedule.

`stderr` is a delete-one-chain jackknife error. Finite projection and incomplete equilibration can introduce additional biases. Dynamic SWAP reports round trips from the empty region to the largest sampled cut and back in `diagnostics.trips`. For Equilibrium Increment, `diagnostics.cuts` reports window counts and the minimum effective fraction for reweighting, without an autocorrelation correction. Endpoint, enhanced dynamic and equilibrium sampling use 64-bit masks and support N ≤ 64. Use basic dynamic sampling or fixed SWAP for larger systems.

## Reusing endpoint samples

Call `renyi2_entropy(chains, N, A)` with a collection of independent runs. Within each run, each free endpoint is a length-N binary occupation vector or an integer with site 1 in the least significant bit. Here is a small exact example.

```julia
chains = [[Bool[0,0], Bool[1,1]] for _ in 1:6]
s = renyi2_entropy(chains, 2, 1)
@assert s.S2 ≈ log(2)
```

For simulation data, use independent runs of the same model and K. Store both `copy(c.initial)` and `state_at(c, K)` in the same run. The two endpoints are correlated. Endpoint frequencies are proportional to projected amplitudes. Midpoint configurations, thermal samples and mean densities cannot be substituted. Without a model, verify symmetry before setting `periodic=true` or `reflect=true`. The three replica estimators require fresh sampling from the model.

`status=:no_overlap` flags inadequate endpoint overlap. Other flags include `:no_error_estimate` for missing uncertainty, `:weak_signal` for estimates within two standard errors of zero and `:outside_physical_range` for an unphysical statistical estimate. Negative estimates are left unclipped.
