# From one measurement to error bars with `observe` in RydbergQMC.jl

[中文](observations_cn.md) · [Complete Julia script](../examples/observations.jl) · [1D chains and threading](example_en.md) · [Function reference](functions_en.md#sample)

**Sites 3 and 4 are excited together in 1.86% of the samples. Why is their connected correlation negative?** In the projector samples for this seven-site open chain the individual excitation probabilities are about 60.69% and 11.33%. Independent occupations would give a joint probability of about 6.88%. The measured value falls short by about 5.02 percentage points.

Use the same samples to compute the three probabilities and their uncertainties, then compare thermal and projector simulations. Start with the [short example](#start), choose [what to store](#outputs), or jump to [correlation errors](#connected) and [blocking diagnostics](#blocking) to analyze existing data.

![Thermal and projector site occupations on a seven-site chain, with the connected correlation matrix at the projector midpoint](figures/observations.svg)

The error bars on the left show one standard error estimated from block means. On the right, blue indicates negative correlations and orange positive ones. The diagonal gives the occupation variance at each site. This run uses the full projector length `M=256`. We [check its finite-length bias](#projection) below.

<a id="start"></a>

## 1. Run the full example or try one measurement

Run either command in the project root containing `Project.toml`. The first prints the results. The second also writes the tables and figure.

```sh
julia --project=. examples/observations.jl
julia --project=. examples/observations.jl --csv --plot
```

The example uses this checkout and Julia standard libraries. The flags work independently. Files go under `results/observations/`. Repeating a command replaces the corresponding files.

| File | Contents |
|---|---|
| `sites.csv` | 14 data rows, seven per ensemble. Each site has `mean`, `std`, `stderr`, `tau_int` and `ess`. |
| `pairs.csv` | 49 data rows. Each ordered pair has the projector midpoint second moment, connected correlation and their respective standard errors. |
| `observations.svg` | The figure at the top of this page, viewable in a browser. |

**To work through the example**, start `julia --project=. -t 4` in the project root and run the Julia blocks in order. Begin with site 4 alone.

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

In units of $\Omega=1$ and unit lattice spacing, all pairs interact via $V_{ij}=1.2^6/|i-j|^6$. Site numbering starts at 1. These values come from Julia 1.13.0 with the seeds above. A different Julia version or random stream can change the last digits or the trajectory.

| Field | Example value | Interpretation |
|---|---:|---|
| `site4.mean` | 0.11328 | Estimated excitation probability at site 4. |
| `site4.std` | 0.31697 | Spread of the individual binary measurements. |
| `site4.stderr` | 0.01934 | Uncertainty in the estimated mean. This gives the plotted error bar. |
| `site4.tau_int` | 7.628 | Integrated autocorrelation time in saved-sample intervals. |
| `site4.ess` | 268.5 | At this block size, 4,096 correlated measurements carry about as much information as 269 independent ones. |

Report $\langle n_4\rangle=0.1133\pm0.0193$ for this run with `M=256` and block size 64. This error covers sampling uncertainty only.

<a id="outputs"></a>

## 2. Choose the observable and what to retain

`observe` is called once per retained sample with the current `c::Cell`. Treat it as read-only. A callback may return a real scalar, a real vector or matrix, or a nested `NamedTuple` of these values. The callback never runs during warmup. Its first result fixes the layout, so keep dimensions, field names and order consistent. Here `N=params.Niter` counts retained rows.

| Pass as `observe` | One measurement | Default output shape |
|---|---|---|
| `n` or `density` | Mean excitation density across the chain | `(N,)` |
| `c -> n_i(c, 4)` | Occupation of site 4 | `(N,)` |
| `n_i` | Occupations at all sites | `(N, L)` |
| `c -> n_in_j(c, 3, 4)` | One pair product | `(N,)` |
| `n_in_j` | All pair products, including the diagonal | `(N, L, L)` |
| `occupation_observables` | Density, site vector and pair matrix from one slice | `.n`, `.n_i` and `.n_in_j` follow the shapes above |
| `(density, boundary_energy)` | Two scalar callbacks on a projector chain | `(N, 2)` |

`n(c)` is the fraction of excited sites. The field `c.n` is an operator count, best read through `expansion_order(c)` or `site_identity_count(c)`. Built-in occupations use `p=0` on thermal chains and `p=c.M÷2` on projector chains. For another slice, use `state_at(c,p)`.

Pass `output` and `blocksize` after the semicolon. In `params`, `warmup` counts discarded sweeps and `thin` counts sweeps per retained row. The total is `warmup + thin*Niter`.

| Goal | Keyword | Result `r` |
|---|---|---|
| Plot a trace or reblock later | `output=:samples`, the default | `Float64` arrays with time first. Named tuples store traces by field. |
| Keep means, spreads and error bars | `output=:stats` | `r.mean`, `r.std`, `r.stderr`, `r.tau_int` and `r.ess` each follow the structure of one observation. |
| Propagate nonlinear errors or run more diagnostics | `output=:both` | `r.samples` and `r.stats` from the same chain, with one callback evaluation per measurement. |

With `return_info=true`, the chosen result moves under `r.data`. For example, use `r.data.stats.mean` with `:both`. The fields `r.sweeps`, `r.peak_count` and `r.near_cutoff` remain at the outer level.

<a id="finite"></a>

## 3. Measure thermal energy and occupations together

Merge the expansion order and built-in occupations into one named tuple. With `output=:stats` the sampler updates running moments for the current block and across completed blocks.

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

The chain runs for 4,608 sweeps. The peak expansion order after warmup is 77, below the 95% guard on a capacity of 128. `cutoff=:error` raises an error if the guard is reached. Increase `pT.M` and repeat the run in that case.

Thermal energy depends linearly on the mean expansion order, $E_\beta=S-\langle n_{\rm op}\rangle/\beta$, where $S$ is `model.shift`. Its standard error is `t.stderr.order / β`. This run gives a total energy of $-3.76986\pm0.05173$, compared with $-3.75286$ from exact diagonalization (ED) at the same inverse temperature. The mean density is $0.39966\pm0.00411$.

<a id="projector"></a>

## 4. Return a scalar, a vector and a matrix from a projector callback

For projector SSE, `p0.M` is the full positive even string length, with 128 operators on either side of the midpoint here. `occupation_observables(c)` reconstructs the midpoint once. Its lazy pair matrix reads from the same vector. With `:both`, each row is saved by value before any buffer can be reused.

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

The shapes are `(4096,)` for `x.m`, `(4096,7)` for `x.n_i` and `(4096,7,7)` for `x.n_in_j`. Read `x.n_i[1,:]` for the first retained configuration and `x.n_i[:,4]` for the time trace at site 4. Reusing the seed from section 1 checks that the scalar and joint callbacks give the same site measurement. The two runs replay one random trajectory.

The projector count estimator $E=S-(M/\langle m\rangle)L\Omega/2$ involves a reciprocal of a mean. Pass the transformation to `block_stats` so it computes the energy at the full mean and each leave-one-block-out mean. Here the result is $-4.35293\pm0.05535$, compared with the ED ground-state energy of $-4.36188$. Read `E0.estimate` and `E0.stderr` for the energy and its standard error. The fields `E0.std`, `E0.tau_int` and `E0.ess` describe the input counts `m`.

<a id="connected"></a>

## 5. Compute connected correlations and their standard errors

Let $\rho_i=\langle n_i\rangle$ and $Q_{ij}=\langle n_i n_j\rangle$. Compute the individual averages before taking the difference.

$$
C_{ij}=Q_{ij}-\rho_i\rho_j.
$$

Keep the three traces aligned to estimate the uncertainty in this difference. The `include` below loads the helpers from the [script](../examples/observations.jl). Loading it defines the functions without starting another chain.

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

| Quantity | Estimate | Block standard error |
|---|---:|---:|
| $\rho_3$ | 0.60693 | 0.02429 |
| $\rho_4$ | 0.11328 | 0.01934 |
| $Q_{34}$ | 0.01855 | 0.00432 |
| $C_{34}$ | −0.05020 | 0.00840 |

This resolves the opening question. With $\rho_3\rho_4\approx0.06875$, the difference is $C_{34}\approx0.01855-0.06875=-0.05020$. The field `s.stderr.n_in_j[3,4]` gives the error on $Q_{34}$ alone. The helper `connected_stderr` deletes the same block from all three traces and recomputes $C_{34}$ for each omission, preserving their covariance. The identity $C_{ii}=\rho_i(1-\rho_i)$ helps detect indexing or slice mistakes.

<a id="blocking"></a>

## 6. Choose the block size on a single trace

The default `output=:samples` can return a scalar trace directly. Replay the trajectory from section 4 with the same seed to check agreement before varying the block size. If you already have `x.n_i`, column 4 is sufficient.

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

`autocorrelation(trace,4)` returns the coefficients for lags 0 through 4, approximately `[1.000, 0.743, 0.597, 0.493, 0.420]`. Neighboring records are strongly correlated.

| Block size | Full blocks | SE of $\rho_4$ | $\tau_{\rm int}$ | SE of $C_{34}$ |
|---:|---:|---:|---:|---:|
| 1 | 4096 | 0.004953 | 0.500 | 0.002696 |
| 8 | 512 | 0.010933 | 2.436 | 0.005301 |
| 32 | 128 | 0.016928 | 5.841 | 0.007487 |
| 64 | 64 | 0.019344 | 7.628 | 0.008395 |
| 128 | 32 | 0.021447 | 9.376 | 0.008805 |
| 256 | 16 | 0.016722 | 5.700 | 0.008212 |

With block size 1 this estimator gives $\tau_{\rm int}=0.5$ for any nonconstant trace. Treating the observations as independent here would understate the error at site 4 by a factor of nearly four. Size 256 leaves only 16 blocks, making the error estimate itself noisy. For production runs, collect more data and look for a range of block sizes with stable errors and enough complete blocks.

Let $b$ be the block size, $B$ the number of complete blocks and $U=bB$ the number of records used. Write $s_x$ for the sample standard deviation over single observations with divisor $U-1$, and $s_b$ for the standard deviation of block means with divisor $B-1$. The package computes these diagnostics for each component.

$$
\mathrm{std}=s_x,\qquad
\mathrm{stderr}=\frac{s_b}{\sqrt B},\qquad
\tau_{\rm int}=\frac{b\,s_b^2}{2s_x^2},\qquad
\mathrm{ESS}=\frac{U}{2\tau_{\rm int}}.
$$

- `tau_int` uses saved-sample intervals. With `thin=5` each interval spans five sweeps. The saved trace cannot recover information at skipped lags.
- For a constant trace, `std` and `stderr` vanish, and `tau_int` and `ess` are `NaN`. If observations vary but all block means coincide, `tau_int=0` and `ess=NaN`.
- `blocksize` defaults to `isqrt(Niter)`. At least two full blocks must fit. Only statistics drop an incomplete final block. When comparing against the raw data, use `1:s.used`.

<a id="projection"></a>

## 7. Separate projection bias from sampling error

A longer Monte Carlo run improves statistical precision. For a projector calculation the projection power must also be large enough. A seven-site system has only 128 basis states, so we can compute the exact midpoint target for each finite string length.

The example helper `pair_reference` constructs $H$ with the negative flip matrix elements used by SSE. Given `M`, it starts from the equal-amplitude trial state, applies $S I-H$ a total of $M/2$ times, normalizing each step, and uses squared amplitudes for diagonal observables. Omitting `M` selects the ground state directly. The package limits dense matrices to $L\le12$.

```julia
ref256 = pair_reference(lat, model, 3, 4; M=256)
ref512 = pair_reference(lat, model, 3, 4; M=512)
ref0 = pair_reference(lat, model, 3, 4)
@show ref256 ref512 ref0
@show abs(ref256.C - ref0.C) abs(ref512.C - ref0.C)
```

| Calculation | $\langle n_3\rangle$ | $C_{34}$ |
|---|---:|---:|
| Monte Carlo, `M=256` | 0.60693 ± 0.02429 | −0.05020 ± 0.00840 |
| Exact projection, `M=256` | 0.60114 | −0.05804 |
| Exact projection, `M=512` | 0.62594 | −0.05034 |
| Ground-state ED | 0.62778 | −0.04975 |

The finite projection bias in $C_{34}$ at `M=256` is about 0.00830, close to one standard error of this run. The particular random estimate happens to fall very near the ground-state value. At `M=512` the exact projection bias drops to about 0.00060. For systems beyond ED, hold the model fixed, double the projection length and repeat with independent seeds.

<a id="memory"></a>

## 8. Keep memory under control on larger systems

Raw pair matrices alone take $8NL^2$ bytes. At $L=100$ and $N=50{,}000$, that is about 4 GB. The `:stats` mode uses a fixed set of running moments per component. Its storage grows as $L^2$ independently of the sample count. Visiting all pairs still takes $O(L^2)$ work per measurement.

**For local densities and their errors**, pass `n_i` to skip the full pair matrix. If you also need an error bar on the spatial average, measure that scalar directly to preserve correlations between sites. The next callback returns a nested named tuple.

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

**For a connected correlation and error on one pair**, keep only the two occupations and their `2×2` product matrix. Original sites 3 and 4 become local indices 1 and 2 below. Each row has six real values regardless of the total system size.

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

**For a single unconnected product**, pass `c -> n_in_j(c,3,4)`. It tracks only the two selected sites. Retain the relevant samples up front if you plan to reblock or propagate nonlinear errors later. The marginal summaries in `:stats` cannot reconstruct a joint time trace.

<a id="checks"></a>

## 9. Migrate existing code and check results

The older form `(density, boundary_energy)` still produces two scalar columns. Every callback in a tuple or vector of callbacks must return a scalar. To mix vectors or matrices with other measurements, use **one callback returning a named tuple**, for example `c -> (rho=n_i(c), energy=boundary_energy(c))`.

This short run illustrates result nesting, warmup, thinning and partial blocks. Use it as an interface check only.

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

Use these checks when adapting the example.

- **Missing field.** Inspect `keys(r)` first. With `return_info=true` look under `.data`. With `:both` then choose `.samples` or `.stats`.
- **Changing shape or nonfinite values.** Keep the same field order and array sizes on every measurement. Statistics require finite inputs. Use `copy(c)` for a cell snapshot across sweeps. Leave the borrowed cell and shared model unchanged.
- **Small reported errors but disagreement between chains.** Check warmup, block size and string length separately. Give each parallel chain a separate random stream and mutable buffers. See the [threaded example](example_en.md).
- **Missing new functions.** Restart Julia from this checkout with `julia --project=.` and check `using RydbergQMC; pathof(RydbergQMC)`. The path should point to this checkout’s `src/RydbergQMC.jl`.

[Both samplers](functions_en.md#sample) · [Observables](functions_en.md#obs) · [Statistics and autocorrelation](functions_en.md#stats) · [Example helpers](functions_en.md#examples) · [Simulation guide](guide.en.md)
