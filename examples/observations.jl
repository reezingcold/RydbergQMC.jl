# Run from the project root with julia --project=. examples/observations.jl [--csv] [--plot]
using RydbergQMC, Random, LinearAlgebra

# Delete the same block from all three moments to preserve their covariance.
function connected_stderr(samples, i, j, blocksize)
    blocksize > 0 || throw(ArgumentError("blocksize must be positive"))
    nblocks = size(samples.n_i, 1) ÷ blocksize
    nblocks >= 2 || throw(ArgumentError("need two complete blocks"))
    used = nblocks * blocksize

    function omitted_means(x)
        blocks = reshape(view(x, 1:used), blocksize, nblocks)
        sums = vec(sum(blocks; dims=1))
        return (sum(sums) .- sums) ./ (used - blocksize)
    end

    ni = omitted_means(@view samples.n_i[:, i])
    nj = omitted_means(@view samples.n_i[:, j])
    nij = omitted_means(@view samples.n_in_j[:, i, j])
    estimates = nij .- ni .* nj
    center = sum(estimates) / nblocks
    return sqrt((nblocks - 1) / nblocks * sum(abs2, estimates .- center))
end

# Small-system reference for one pair. Use the same basis as the positive
# projector and an equal-amplitude trial state. Site 1 is the highest bit.
function pair_reference(lat, model, i, j; M=nothing)
    lat.M_int == model.V || throw(ArgumentError("lattice and model couplings must match"))
    1 <= i <= lat.L && 1 <= j <= lat.L || throw(ArgumentError("site outside the chain"))
    H = Hamiltonian(lat, -model.Ω, model.δ)
    if isnothing(M)
        ψ = eigen(Symmetric(H), 1:1).vectors[:, 1]
    else
        M isa Integer && M > 0 && iseven(M) || throw(ArgumentError("use a positive even M"))
        ψ = normalize!(ones(size(H, 1)))
        A = model.shift * I - H
        for _ in 1:(M ÷ 2)
            ψ = normalize!(A * ψ)
        end
    end
    p = abs2.(ψ)
    xi = [isodd(x >> (lat.L - i)) for x in 0:(length(p) - 1)]
    xj = [isodd(x >> (lat.L - j)) for x in 0:(length(p) - 1)]
    ρi, ρj = dot(p, xi), dot(p, xj)
    Q = dot(p, xi .& xj)
    return (ni=ρi, nj=ρj, Q=Q, C=Q-ρi*ρj)
end

function observations_example(seed=2026)
    lat = rydberg_chain_obc(7, 1.2^6)
    model = SSEModel(lat; Ω=1.0, δ=0.8, ϵ=0.01)
    β = 2.0
    blocksize = 64
    pT = (M=128, warmup=512, Niter=4096, thin=1)
    params = (M=256, warmup=512, Niter=4096, thin=1)
    i, j = 3, 4

    # 1. Keep the thermal statistics only. Merge a scalar with the three
    # occupation observables so all four come from the same retained cell.
    thermal = finite_temperature_sse(model, β, pT,
        c -> merge((order=expansion_order(c),), occupation_observables(c));
        rng=Xoshiro(seed), output=:stats, blocksize, return_info=true, cutoff=:error)
    t = thermal.data
    println("Thermal peak expansion order = ", thermal.peak_count, " / ", pT.M)
    println("Thermal energy = ", finite_energy(model, β, t.mean.order), " ± ",
            t.stderr.order / β, "   ED = ", exact_energy(lat, model.Ω, model.δ; β))
    println("Thermal density = ", t.mean.n, " ± ", t.stderr.n, "   sample SD = ", t.std.n)
    println("Density τ_int = ", t.tau_int.n, "   effective samples = ", t.ess.n)
    println("Thermal site occupations = ", t.mean.n_i)

    # 2. Retain the projector traces as well for nonlinear observables.
    observe(c) = merge((m=site_identity_count(c),), occupation_observables(c))
    run = zero_temperature_sse(model, params, observe;
        rng=Xoshiro(seed + 1), output=:both, blocksize)
    samples, stats = run.samples, run.stats
    @assert (stats.nblocks, stats.discarded) == divrem(params.Niter, blocksize)
    @assert size(samples.n_in_j) == (params.Niter, model.L, model.L)
    @assert diag(stats.mean.n_in_j) ≈ stats.mean.n_i
    @assert stats.mean.n ≈ sum(stats.mean.n_i) / model.L
    println("\nMidpoint site occupations = ", stats.mean.n_i)
    println("Pair sample dimensions (sample, i, j) = ", size(samples.n_in_j))
    println("Projector blocks = ", stats.nblocks, " × ", stats.blocksize)

    # The count estimator is nonlinear. Apply it to each leave-one-block-out mean.
    energy(m) = projector_energy(model, params.M, m)
    e = block_stats(samples.m; blocksize, transform=energy)
    println("Projector energy = ", e.estimate, " ± ", e.stderr,
            "   ground-state ED = ", exact_energy(lat, model.Ω, model.δ))

    # The error of the pair product differs from that of the connected moment.
    ρ = stats.mean.n_i
    C = stats.mean.n_in_j - ρ * ρ'
    @assert issymmetric(C) && diag(C) ≈ ρ .* (1 .- ρ)
    println("⟨n₃n₄⟩ = ", stats.mean.n_in_j[i, j], " ± ", stats.stderr.n_in_j[i, j])
    println("C₃₄ = ", C[i, j], " ± ", connected_stderr(samples, i, j, blocksize))

    # 3. Replay the same projector chain with just one scalar callback.
    # This consistency check is optional. It adds no independent samples.
    trace = zero_temperature_sse(model, params, c -> n_i(c, j);
                                 rng=Xoshiro(seed + 1), output=:samples)
    @assert trace == samples.n_i[:, j]
    from_trace = block_stats(trace; blocksize)
    @assert from_trace.estimate ≈ stats.mean.n_i[j]
    @assert from_trace.stderr ≈ stats.stderr.n_i[j]
    println("\nSite 4 autocorrelations (lags 0 to 4) = ", autocorrelation(trace, 4))
    println("Block size   Blocks   SE(site 4)   τ_int(site 4)   SE(C₃₄)")
    for b in filter(w -> 2w <= params.Niter, (1, 8, 32, 64, 128, 256))
        r = block_stats(trace; blocksize=b)
        println(join((b, r.nblocks, round(r.stderr; digits=6), round(r.tau_int; digits=3),
                      round(connected_stderr(samples, i, j, b); digits=6)), "\t"))
    end

    # 4. Separate finite projection bias from Monte Carlo uncertainty.
    println("\nExact reference for ⟨n₃⟩ and C₃₄")
    for M in (params.M, 2 * params.M, nothing)
        ref = pair_reference(lat, model, i, j; M)
        label = isnothing(M) ? "Ground state" : "M = $M"
        println(label, "   ", ref.ni, "   ", ref.C)
    end
    return (; thermal, run, C)
end

# Save one row per site for both ensembles and one row per projector pair.
function save_observation_csv(result, dir)
    mkpath(dir)
    sites = joinpath(dir, "sites.csv")
    pairs = joinpath(dir, "pairs.csv")
    t, s = result.thermal.data, result.run.stats
    open(sites, "w") do io
        println(io, "ensemble,site,mean,std,stderr,tau_int,ess")
        for (label, stats) in (("thermal", t), ("projector", s))
            for i in eachindex(stats.mean.n_i)
                println(io, join((label, i, stats.mean.n_i[i], stats.std.n_i[i],
                                  stats.stderr.n_i[i], stats.tau_int.n_i[i], stats.ess.n_i[i]), ','))
            end
        end
    end
    open(pairs, "w") do io
        println(io, "i,j,mean_ni_nj,stderr_ni_nj,connected,stderr_connected")
        for i in axes(result.C, 1), j in axes(result.C, 2)
            se = connected_stderr(result.run.samples, i, j, s.blocksize)
            println(io, join((i, j, s.mean.n_in_j[i,j], s.stderr.n_in_j[i,j],
                              result.C[i,j], se), ','))
        end
    end
    return (; sites, pairs)
end

include(joinpath(@__DIR__, "observation_plot.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    result = observations_example()
    dir = joinpath(@__DIR__, "..", "results", "observations")
    if "--csv" in ARGS
        println("Saved ", save_observation_csv(result, dir))
    end
    if "--plot" in ARGS
        println("Saved ", save_observation_plot(result, joinpath(dir, "observations.svg")))
    end
end
