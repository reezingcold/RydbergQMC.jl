# Example-only reporting. The package itself performs no plotting or file I/O.
module ExampleReporting
export report, save_trace
function report(label, stats)
    println(label, " = ", round(stats.estimate; digits=6), " ± ", round(stats.stderr; digits=6),
            "   τ_int ≈ ", round(stats.tau_int; digits=2), "   ESS ≈ ", round(stats.ess; digits=1))
end

function save_trace(name, counts, transform, ed, blocksize)
    dir = mkpath(joinpath(@__DIR__, "..", "results"))
    xs = blocksize:blocksize:length(counts)
    sums = cumsum(counts)
    ys = [transform(sums[i]/i) for i in xs]
    if "--csv" in ARGS
        path = joinpath(dir, name * ".csv")
        open(path, "w") do io
            println(io, "sample,count,running_energy,ed")
            for i in eachindex(counts)
                energy = iszero(sums[i]) && name == "zeroT" ? NaN : transform(sums[i]/i)
                println(io, i, ',', counts[i], ',', energy, ',', ed)
            end
        end
        println("Saved ", path)
    end
    "--plot" in ARGS || return
    lo, hi = min(minimum(ys), ed), max(maximum(ys), ed)
    pad = max(0.1*(hi-lo), 0.001)
    lo -= pad
    hi += pad
    x(i) = 104 + 738*i/last(xs)
    y(e) = 395 - 300*(e-lo)/(hi-lo)
    title = name == "zeroT" ? "Projector SSE" : "Finite-temperature SSE"
    path = joinpath(dir, name * ".svg")
    open(path,"w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="900" height="470" viewBox="0 0 900 470">
        <title>$title running total energy, sampled every $blocksize retained sweeps</title>
        <rect width="900" height="470" fill="white"/>
        <g font-family="sans-serif" fill="#192d3e" font-size="14">
        <text x="54" y="40" font-weight="bold" font-size="23">$title · total energy</text>
        <text x="54" y="65" fill="#526578">Running estimate after warmup · one point every $blocksize samples</text>
        <text x="842" y="40" text-anchor="end" fill="#ba4e19">ED = $(round(ed; digits=6))</text>""")
        for t in range(lo,hi;length=5)
            println(io, """<path d="M104 $(y(t)) H842" stroke="#dbe4eb"/>
                <text x="94" y="$(y(t)+5)" text-anchor="end">$(round(t; digits=4))</text>""")
        end
        for t in range(0,last(xs);length=5)
            println(io, """<text x="$(x(t))" y="420" text-anchor="middle">$(round(Int,t))</text>""")
        end
        points = join(("$(round(x(i);digits=2)),$(round(y(v);digits=2))" for (i,v) in zip(xs,ys))," ")
        println(io, """<path d="M104 $(y(ed)) H842" stroke="#ba4e19" stroke-width="2" stroke-dasharray="6 4"/>
        <polyline points="$points" fill="none" stroke="#087e82" stroke-width="2" stroke-linejoin="round"/>
        <text x="473" y="451" text-anchor="middle">Retained samples</text></g></svg>""")
    end
    println("Saved ", path)
end
end
