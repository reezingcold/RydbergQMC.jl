# julia --project=. benchmark/benchmarks.jl [steps] [repeats]
# For a source-only baseline, pass its root as a third argument and run in
# that version's environment (the historical code imports StatsBase).
using Random
const STEPS = parse(Int, get(ARGS, 1, "1000"))
const REPEATS = parse(Int, get(ARGS, 2, "5"))
const BASELINE = get(ARGS, 3, "")
@assert STEPS >= 1 && REPEATS >= 1
if isempty(BASELINE)
    using RydbergQMC
    const ThermalAPI = RydbergQMC
    const ProjectorAPI = RydbergQMC
else
    const ThermalAPI = Module(:ThermalAPI)
    const ProjectorAPI = Module(:ProjectorAPI)
    for (api, file) in ((ThermalAPI,"FiniteTemperatureSSE.jl"), (ProjectorAPI,"ZeroTemperatureSSE.jl"))
        Core.eval(api, :(include(p) = Base.include($api, p)))
        Base.include(api, abspath(BASELINE, "src", file))
    end
end

read_count(c) = c.n
function measure(label, f)
    f(10)  # JIT warmup is outside the measurements
    times, bytes = Float64[], Int[]
    for i in 1:REPEATS
        GC.gc()
        Random.seed!(114514+i)
        t = @timed f(STEPS)
        @assert length(t.value) == STEPS && all(isfinite, t.value)
        push!(times, t.time)
        push!(bytes, t.bytes)
    end
    med(x) = sort(x)[cld(length(x), 2)]
    println(label, "   median μs/sweep = ", round(1e6*med(times)/STEPS; digits=3),
            "   allocated bytes/run = ", med(bytes))
end

function benchmark()
    V = 15.625
    f = ThermalAPI.rydberg_chain_obc(11,V)
    z = ProjectorAPI.rydberg_chain_obc(11,V)
    Ωf, Ωz = V/1.2^6, V/1.4^6
    pf = (β=0.7, Ω=Ωf, δ=3Ωf, ϵ=0.01)
    pz = (Ω=Ωz, δ=2Ωz, ϵ=0.001)
    println("Julia ", VERSION, ", ", Sys.ARCH, ", ", Threads.nthreads(),
            " thread(s), steps = ", STEPS, ", repeats = ", REPEATS)
    measure("finite T", n -> ThermalAPI.finite_temperature_sse(f,pf,(M=300,Niter=n),read_count))
    measure("zero T  ", n -> ProjectorAPI.zero_temperature_sse(z,pz,(M=1400,Niter=n),read_count))
end
benchmark()
