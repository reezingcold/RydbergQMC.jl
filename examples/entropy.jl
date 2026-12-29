# julia --project=. -t 4 examples/entropy.jl
using RydbergQMC

# Reproduce the N=8 periodic-chain example with the minimum-image distance.
function entropy_example()
    n = 8
    lat = Lattice(n)
    for j in 2:n, i in 1:j-1
        distance = min(j-i, n-j+i)
        add_bond!(lat, i, j, 1.2^6 / distance^6)
    end
    model = SSEModel(lat; Ω=1., δ=1.5, ϵ=0.01)
    result = renyi2_entropy(model; periodic=true, profile=true, seed=311280000)
    println("K = ", result.diagnostics.K, "    method = ", result.method)
    for row in result.curve
        println("ℓ = ", row.l, "    S₂ = ", row.S2, " ± ", row.stderr)
    end
    println("Round trips per chain = ", result.diagnostics.trips)
    return result
end

abspath(PROGRAM_FILE) == (@__FILE__) && entropy_example()
