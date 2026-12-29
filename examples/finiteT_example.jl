include(joinpath(@__DIR__, "..", "src", "FiniteTemperatureSSE.jl"))
include(joinpath(@__DIR__, "report.jl"))
using .ExampleReporting, Random

function finite_example(seed=114514)
    lat = rydberg_chain_obc(11, 15.625)
    Ω = 15.625 / 1.2^6
    β = 0.7
    model = SSEModel(lat; Ω, δ=3Ω, ϵ=0.01)
    params = (M=300, warmup=8_000, Niter=72_000)
    run = finite_temperature_sse(model, β, params, (expansion_order,density);
                                 rng=Xoshiro(seed), cutoff=:error, return_info=true)
    counts = @view run.data[:,1]
    energy(n) = finite_energy(model, β, n)
    ref = exact_energy(lat, Ω, model.δ; β)
    println("Peak order = ", run.peak_count, " / ", params.M, "   ED = ", ref)
    report("Thermal energy", block_stats(counts; blocksize=1000, transform=energy))
    report("Excitation density", block_stats(@view(run.data[:,2]); blocksize=1000))
    if "--plot" in ARGS || "--csv" in ARGS
        save_trace("finiteT", counts, energy, ref, 250)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && finite_example()
