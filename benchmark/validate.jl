# Julia --project=. benchmark/validate.jl
# Same example settings across independent chains and both staggered starts.
using RydbergQMC, Random, LinearAlgebra

function validate(projector)
    V, L, β = 15.625, 11, 0.7
    Ω = V / (projector ? 1.4 : 1.2)^6
    δ, ϵ, M = projector ? (2Ω, 0.001, 1400) : (3Ω, 0.01, 300)
    lat = rydberg_chain_obc(L,V)
    model = SSEModel(lat; Ω, δ, ϵ)
    params = (; M, warmup=8000, Niter=72000)
    E = exact_energy(lat, Ω, δ; β=projector ? Inf : β)
    transform(x) = projector ? projector_energy(model,M,x) : finite_energy(model,β,x)
    println(projector ? "Zero T" : "Finite T", "   ED = ", E)
    estimates = Float64[]
    for (k, seed) in enumerate((114514, 71, 109, 523))
        rng = Xoshiro(seed)
        initial = k == 1 ? nothing : k == 2 ? falses(L) : isodd.((1:L) .+ k)
        data = if projector
            zero_temperature_sse(model, params, (site_identity_count, density); rng, initial)
        else
            finite_temperature_sse(model, β, params, (expansion_order,density);
                                   rng, initial, cutoff=:error)
        end
        trace = @view data[:,1]
        est = block_stats(trace; blocksize=1000, transform)
        pop = block_stats(@view(data[:,2]); blocksize=1000)
        push!(estimates, est.estimate)
        errors = [block_stats(trace; blocksize=b,transform).stderr for b in (500,1000,2000)]
        println("  seed ",seed, "   E = ", est.estimate, "   SE[500,1000,2000] = ", errors,
                "   density = ", pop.estimate, " ± ",pop.stderr)
        flush(stdout)
    end
    n = length(estimates)
    avg = sum(estimates)/n
    se = sqrt(sum(x->(x-avg)^2, estimates)/(n*(n-1)))
    println("  Mean of ",n," chains = ", avg," ± ",se, " (between-chain SE)")
end

BLAS.set_num_threads(1)
validate(false)
validate(true)
