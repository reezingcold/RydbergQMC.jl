# Run from the project root with julia --project=. examples/square.jl
using RydbergQMC, Random

function square_example()
    lattice = rydberg_square_obc(2, 2, 1.2)
    model = SSEModel(lattice; Ω=1.5, δ=-0.65, ϵ=0.05)
    # Reuse a midpoint buffer. The closure belongs to this one chain.
    buffer = Vector{Bool}(undef, lattice.L)
    pair(c) = let x = state_at!(buffer, c, c.M÷2)
        x[1] && x[4]
    end
    for K in (4, 16, 64)
        samples = zero_temperature_sse(model, (M=K, warmup=1000, Niter=20_000),
            (boundary_energy, density, pair); rng=Xoshiro(99+K))
        println("K = ", K)
        for (j, label) in enumerate(("Edge energy", "Midpoint density", "⟨n₁ n₄⟩"))
            stat = block_stats(@view(samples[:,j]); blocksize=200)
            println("  ", label, " = ", stat.estimate, " ± ", stat.stderr)
        end
    end
    println("Ground-state ED = ", exact_energy(lattice, model.Ω, model.δ))
end

abspath(PROGRAM_FILE) == (@__FILE__) && square_example()
