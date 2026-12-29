# The samplers share the existing SSE line-update kernel. Keep their internal
# names private and expose a single interface for all Rényi-2 estimators.
include("entropy/swap.jl")
include("entropy/dynamic.jl")
include("entropy/equilibrium.jl")
include("entropy/endpoint.jl")

function _entropy_sites(A, n)
    if A isa Integer
        !(A isa Bool) && 0 <= A <= n || throw(ArgumentError("prefix length must lie in 0:$n"))
        return collect(1:Int(A))
    end
    !(A isa Number) && applicable(iterate, A) ||
        throw(ArgumentError("A must be a prefix length or an ordered collection of sites"))
    sites = Int[]
    seen = falses(n)
    for i in A
        i isa Integer && !(i isa Bool) && 1 <= i <= n ||
            throw(ArgumentError("each site must be an integer in 1:$n"))
        seen[i] && throw(ArgumentError("duplicate site $i"))
        seen[i] = true
        push!(sites, i)
    end
    return sites
end

function _check_entropy_symmetry(model, periodic, reflect)
    n = model.L
    for j in 2:n, i in 1:j-1
        v = model.V[i,j]
        periodic && v != model.V[mod1(i+1,n),mod1(j+1,n)] &&
            throw(ArgumentError("periodic=true requires translation-invariant couplings"))
        reflect && v != model.V[n+1-i,n+1-j] &&
            throw(ArgumentError("reflect=true requires reflection-invariant couplings"))
    end
end

# Reorder the graph once so the seam kernels always act on 1:l. In general
# the new labels do not admit cyclic shifts, even if the physical chain did.
function _entropy_order(model, sites, periodic)
    n = model.L
    if sites == 1:length(sites) ||
       (periodic && all(k -> sites[k] == mod1(sites[1]+k-1, n), eachindex(sites)))
        return model, periodic
    end
    order = vcat(sites, setdiff(1:n, sites))
    lat = Lattice(n)
    for j in 2:n, i in 1:j-1
        v = model.V[order[i],order[j]]
        iszero(v) || add_bond!(lat, i, j, v)
    end
    return SSEModel(lat; Ω=model.Ω, δ=model.δ, ϵ=model.ϵ), false
end

function _entropy_runs(f, jobs, threaded)
    if threaded && Threads.nthreads() > 1
        Threads.@threads for j in 1:jobs
            f(j)
        end
    else
        foreach(f, 1:jobs)
    end
end

function _entropy_start(n, run)
    mode = mod1(run, 4)
    mode == 1 && return nothing
    mode == 3 && return (falses(n), falses(n))
    odd = isodd.(1:n)
    return mode == 2 ? (odd, odd) : (odd, .!odd)
end

function _entropy_row(l, n, s, se)
    (l == 0 || l == n) && return (l=l, S2=0., stderr=0., purity=1., status=:exact)
    status = !isfinite(s) ? :no_overlap :
             (s < -1e-12 || s > min(l,n-l)*log(2)+1e-12) ? :outside_physical_range :
             !isfinite(se) ? :no_error_estimate : s <= 2se ? :weak_signal : :ok
    return (l=l, S2=s, stderr=se, purity=exp(-s), status=status)
end

function _entropy_result(method, rows, profile, diagnostics)
    return (; method, last(rows)..., curve=profile ? rows : nothing, diagnostics)
end

function _entropy_endpoint(ensemble, sites, profile, info)
    m = length(sites)
    cuts = profile ? (0:m) : (m:m)
    estimates = [Endpoint.renyi2(ensemble, view(sites, 1:l)) for l in cuts]
    rows = [(; l, x.S2, x.stderr, x.purity, x.status) for (l,x) in zip(cuts, estimates)]
    final = last(estimates)
    diagnostics = (; info..., final.plugin, final.jackknife_corrected)
    return _entropy_result(:endpoint, rows, profile, diagnostics)
end

function _entropy_dynamic(model, m, cfg, threaded, enhanced)
    (; K, runs, warmup, keep, seed, periodic) = cfg
    sampler = enhanced ? DynamicSwap.OrbitSampler : DynamicSwap.DynamicSampler
    hist = zeros(m+1, runs)
    trips, moves = zeros(Int,runs), zeros(Int,runs)
    _entropy_runs(runs, threaded) do r
        s = sampler(model, K, m; periodic, rng=Xoshiro(seed+r),
                    initial=_entropy_start(model.L,r), l=isodd(r) ? 0 : m)
        trips[r], moves[r] = DynamicSwap.sample!(view(hist,:,r), s, warmup, keep)
    end
    return DynamicSwap.profile(hist), (; enhanced, trips, move_rate=sum(moves)/(runs*keep))
end

function _entropy_swap(model, m, cfg, threaded)
    (; K, runs, warmup, keep, seed, periodic) = cfg
    f = zeros(m+1, runs)
    b = similar(f)
    _entropy_runs((m+1)*runs, threaded) do j
        l, r = (j-1) ÷ runs, mod1(j,runs)
        s = ReplicaSwap.SwapSampler(model, K, l; periodic, rng=Xoshiro(seed+j),
                                    initial=_entropy_start(model.L,r))
        f[l+1,r], b[l+1,r] = ReplicaSwap.sector_means(s, warmup, keep)
    end
    return ReplicaSwap.ratio_profile(f, b), (; sectors=m+1)
end

# Assign each (cut, window, run) a unique stream, unchanged by profile=true.
function _entropy_increment(model, l, cfg, threaded, windows, reweight)
    (; K, runs, warmup, keep, seed, periodic) = cfg
    nw(k) = isnothing(windows) ? ceil(Int,sqrt(k)) : Int(windows)
    grid = EquilibriumIncrement.window_grid(l, nw(l))
    offset = runs * sum(nw, 1:l-1; init=0)
    hist = zeros(l+1, runs, length(grid))
    _entropy_runs(runs*length(grid), threaded) do j
        w, r = cld(j,runs), mod1(j,runs)
        s = EquilibriumIncrement.IncrementSampler(model, K, l, grid[w].lambda;
                periodic, rng=Xoshiro(seed+offset+j), initial=_entropy_start(model.L,r))
        EquilibriumIncrement.sample!(view(hist,:,r,w), s, warmup, keep)
    end
    z = EquilibriumIncrement.increment(hist)
    estimate = reweight == :wham ? EquilibriumIncrement.wham(hist) : z
    row = _entropy_row(l, model.L, estimate.S2, estimate.se)
    return row, (; windows=length(grid), reweight, z.min_ess_fraction)
end

"""
    renyi2_entropy(model::SSEModel; K=2ceil(Int,12model.shift), A=model.L÷2, kwargs...)
    renyi2_entropy(model, K, A=model.L÷2; method=:dynamic, profile=false, ...)
    renyi2_entropy(model, sites::Union{AbstractVector,Tuple}; K=..., kwargs...)
    renyi2_entropy(chains, N, A=N÷2; periodic=false, reflect=periodic, profile=false, seed=...)

Estimate the pure-state second Rényi entropy `-log(tr(ρ_A^2))` in nats at
zero temperature. An integer A selects sites 1:A. An ordered collection
selects those sites, including disconnected regions. The default is half
the chain. The result has fields `S2`, `stderr`, `purity`, `status`, `l`,
`method`, `diagnostics` and `curve`. With `profile=true`, curve[l+1] gives
the estimate for the first l requested sites, including the empty set.

K is the positive even power of the projected ket (S I − H)^K |+⟩. This
is the full length of one free endpoint string or one of four replica arms.
Check convergence by increasing K. The default is a starting heuristic.

- `:dynamic` samples all prefix lengths together. Enhanced permutations
  and independent symmetry shifts are the default for N ≤ 64. Use
  `enhanced=false` for the basic paired-shift sampler.
- `:swap` uses independent fixed-length sectors and a product of ratios.
- `:equilibrium` uses independent λ windows for each requested cut.
  Defaults to ceil(sqrt(l)) windows. Set `windows` to change this or
  `reweight=:wham` for a multi-histogram estimate. Requires N ≤ 64.
- `:endpoint` contracts four distinct independent chains. Requires N ≤ 64
  and at least four runs (five to obtain a jackknife standard error).

Use `runs=8`, `warmup=8000`, `keep=48000` (12000 for equilibrium), `seed`
and `threaded=true` to control sampling. Counts apply per chain per sector
or window. Set `periodic=true` only for uniform rings. This enables symmetry
moves without changing couplings. Endpoint reflection averaging is optional.
Standard errors use whole-chain deletions. Inspect status and convergence
before interpreting small or negative estimates.

For existing samples, `chains[r]` contains free projector endpoints of one
independent run, packed with site 1 in the low bit or given as binary vectors.
Both ends of one string belong to the same chain. All chains must have the
same model and power. Symmetries cannot be checked without a model.

# Example
```julia
m = SSEModel(rydberg_chain_obc(8, 1.2^6); Ω=1., δ=1.5)
r = renyi2_entropy(m, 600, 4; profile=true, seed=17)
r.S2, r.stderr, r.curve
```
"""
function renyi2_entropy(model::SSEModel, K::Integer, A;
        method::Symbol=:dynamic, profile::Bool=false, periodic::Bool=false,
        runs::Integer=8, warmup::Integer=8000, keep::Integer=method == :equilibrium ? 12000 : 48000,
        seed::Integer=rand(UInt32), threaded::Bool=true,
        enhanced::Bool=method == :dynamic && model.L <= 64, windows::Union{Nothing,Integer}=nothing,
        reweight::Symbol=:increment, reflect::Bool=method == :endpoint && periodic)
    method in (:dynamic, :swap, :equilibrium, :endpoint) ||
        throw(ArgumentError("method must be :dynamic, :swap, :equilibrium or :endpoint"))
    model.Ω > 0 || throw(ArgumentError("the projector requires Ω > 0"))
    K > 0 && iseven(K) || throw(ArgumentError("K must be a positive even projection power"))
    minimum_runs = method == :endpoint ? 4 : 2
    runs >= minimum_runs || throw(ArgumentError("need at least $minimum_runs independent runs"))
    warmup >= 0 && keep > 0 && !(warmup isa Bool || keep isa Bool) ||
        throw(ArgumentError("warmup must be nonnegative and keep must be positive"))
    seed >= 0 && !(seed isa Bool) || throw(ArgumentError("use a nonnegative integer seed"))
    isnothing(windows) || (method == :equilibrium && windows > 0 && !(windows isa Bool)) ||
        throw(ArgumentError("windows requires :equilibrium and a positive window count"))
    reweight == :increment || (method == :equilibrium && reweight == :wham) ||
        throw(ArgumentError("choose :increment or :wham for equilibrium reweighting"))
    !enhanced || method == :dynamic || throw(ArgumentError("enhanced is for dynamic SWAP only"))
    !reflect || method == :endpoint || throw(ArgumentError("reflect is for endpoints only"))
    n = model.L
    n > 64 && (method in (:endpoint, :equilibrium) || (method == :dynamic && enhanced)) &&
        throw(ArgumentError("this estimator requires N ≤ 64, use :swap or basic :dynamic"))
    sites = _entropy_sites(A, n)
    _check_entropy_symmetry(model, periodic, reflect)
    m = length(sites)
    cfg = (; K=Int(K), runs=Int(runs), warmup=Int(warmup), keep=Int(keep), seed=Int(seed), periodic)
    Base.checked_add(cfg.warmup, cfg.keep)
    if m == 0 || (m == n && !profile)
        return _entropy_result(method, [_entropy_row(m,n,0.,0.)], profile, cfg)
    end
    if method == :endpoint
        e = Endpoint.ensemble(model, cfg.K; runs=cfg.runs, warmup=cfg.warmup, keep=cfg.keep,
                              seed=cfg.seed, periodic, reflect, threaded)
        return _entropy_endpoint(e, sites, profile, (; cfg..., reflect))
    end
    ordered, shifts = _entropy_order(model, sites, periodic)
    cfg = (; cfg..., periodic=shifts)
    # The full set has purity one exactly. No extra sector/window is needed.
    lastcut = min(m, n-1)
    if method == :equilibrium
        rows = [_entropy_row(0,n,0.,0.)]
        checks = NamedTuple[]
        for l in (profile ? 1 : lastcut):lastcut
            row, info = _entropy_increment(ordered, l, cfg, threaded, windows, reweight)
            push!(rows, row)
            push!(checks, (; l, info...))
        end
        diagnostics = (; cfg..., cuts=checks)
    else
        estimates, info = method == :dynamic ?
            _entropy_dynamic(ordered, lastcut, cfg, threaded, enhanced) :
            _entropy_swap(ordered, lastcut, cfg, threaded)
        rows = [_entropy_row(x.l,n,x.S2,x.stderr) for x in estimates]
        diagnostics = (; cfg..., info...)
    end
    m == n && push!(rows, _entropy_row(n,n,0.,0.))
    return _entropy_result(method, rows, profile, diagnostics)
end

renyi2_entropy(model::SSEModel, K::Integer; A=model.L÷2, kwargs...) =
    renyi2_entropy(model, K, A; kwargs...)
renyi2_entropy(model::SSEModel, sites::Union{AbstractVector,Tuple}; K::Integer=2ceil(Int,12model.shift), kwargs...) =
    renyi2_entropy(model, K, sites; kwargs...)
renyi2_entropy(model::SSEModel; K::Integer=2ceil(Int,12model.shift), A=model.L÷2, kwargs...) =
    renyi2_entropy(model, K, A; kwargs...)

function renyi2_entropy(chains, N::Integer, A; profile::Bool=false, periodic::Bool=false,
                        reflect::Bool=periodic, seed::Integer=rand(UInt32), method::Symbol=:endpoint)
    method == :endpoint || throw(ArgumentError("existing samples support only :endpoint"))
    1 <= N <= 64 && !(N isa Bool) || throw(ArgumentError("endpoint sampling requires 1 ≤ N ≤ 64"))
    seed >= 0 && !(seed isa Bool) || throw(ArgumentError("use a nonnegative integer seed"))
    sites = _entropy_sites(A, Int(N))
    e = Endpoint.ensemble(chains, Int(N); periodic, reflect, seed=Int(seed))
    return _entropy_endpoint(e, sites, profile, (; runs=size(e.frequencies,2), periodic, reflect, seed=Int(seed)))
end
renyi2_entropy(chains, N::Integer; A=N÷2, kwargs...) = renyi2_entropy(chains, N, A; kwargs...)
