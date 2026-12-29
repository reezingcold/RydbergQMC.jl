include(joinpath(@__DIR__, "..", "src", "ZeroTemperatureSSE.jl"))
include(joinpath(@__DIR__, "report.jl"))
using .ExampleReporting, Random

function zero_example(seed=114514)
    lat = rydberg_chain_obc(11, 15.625)
    Ω = 15.625 / 1.4^6
    model = SSEModel(lat; Ω, δ=2Ω, ϵ=0.001)
    K = 1_400  # full length, K/2 powers on each side
    params = (M=K, warmup=8_000, Niter=72_000)
    data = zero_temperature_sse(model, params, (site_identity_count,density,boundary_energy);
                                rng=Xoshiro(seed))
    counts = @view data[:,1]
    energy(m) = projector_energy(model, K, m)  # transform a count MEAN
    ref = exact_energy(lat, Ω, model.δ)
    println("Full length K = ", K, "   ground-state ED = ", ref)
    report("Count energy", block_stats(counts; blocksize=1000, transform=energy))
    report("Midpoint density", block_stats(@view(data[:,2]); blocksize=1000))
    report("Edge energy", block_stats(@view(data[:,3]); blocksize=1000))
    if "--plot" in ARGS || "--csv" in ARGS
        save_trace("zeroT", counts, energy, ref, 250)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && zero_example()
