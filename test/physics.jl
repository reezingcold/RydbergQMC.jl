# Independent of the package's Hamiltonian, bond tables and energy helpers.
# Each row of xy is one site. Site 1 is the most significant bit.
function reference_model(xy, V, Ω, δ, ϵ)
    L = length(xy)
    H = zeros(2^L, 2^L)
    d = δ / (L - 1)
    a = L * Ω / 2
    S = a
    for i in 1:L, j in i+1:L
        dx, dy = xy[i] .- xy[j]
        v = V / (dx^2 + dy^2)^3
        S += max(0, -d, v - 2d) + ϵ * abs(min(d, 2d - v))
        mask = (1 << (L - i)) | (1 << (L - j))
        for x in 0:(2^L - 1)
            if x & mask == mask
                H[x+1,x+1] += v
            end
        end
    end
    for x in 0:(2^L - 1)
        H[x+1,x+1] -= δ * count_ones(x)
        for i in 1:L
            H[x+1,xor(x, 1 << (L - i))+1] = -Ω / 2  # sign-rotated basis
        end
    end
    return H, S, a, [count_ones(x) / L for x in 0:(2^L - 1)]
end

# Compare with a target after coarse blocking. Cap the tolerance so that
# catastrophic mixing cannot silently turn a failed run into a passing test.
function compare_physics(xs, target, floor_tol, max_tol)
    blocks = 40
    @assert length(xs) % blocks == 0
    size_b = length(xs) ÷ blocks
    avg = sum(xs) / length(xs)
    means = vec(sum(reshape(xs, size_b, blocks), dims=1)) ./ size_b
    se = sqrt(sum(abs2, means .- avg) / (blocks * (blocks - 1)))
    @test avg ≈ target atol=clamp(6se, floor_tol, max_tol)
end

function check_physics(lat, xy, V, Ω, δ, ϵ, β, K, seed)
    H, S, a, occ = reference_model(xy, V, Ω, δ, ϵ)
    Niter, warmup = 48_000, 2_000
    density(c) = sum(c[c.M÷2].out_stat) / c.L
    counts(c) = c.n

    @testset "thermal trace" begin
        ρ = exp(-β * H)
        E = tr(ρ * H) / tr(ρ)
        n = dot(occ, diag(ρ)) / tr(ρ)
        M = 48  # Cutoff far above the expected order for all three models.
        data = finite_temperature_sse(lat, (; Ω, δ, ϵ, β), (; M, Niter, warmup),
                                       [counts, density]; rng=Xoshiro(seed))
        @test size(data) == (Niter, 2)
        @test maximum(data[:,1]) < M
        compare_physics(S .- data[:,1] ./ β, E, 0.06, 0.35)
        compare_physics(data[:,2], n, 0.004, 0.018)
        if V == δ == 0
            @test E ≈ -a * tanh(β * Ω / 2)
        end
    end

    @testset "open projector K=$K" begin
        A = S * I - H
        # The normalization of the equal-amplitude trial state cancels.
        Z(k) = sum(A^k)
        ψ = A^(K÷2) * ones(size(H, 1))
        n = dot(occ, abs2.(ψ)) / dot(ψ, ψ)
        Ecount = S - Z(K) / Z(K - 1)
        Eedge = S - Z(K + 1) / Z(K)
        @test Eedge ≈ dot(ψ, H * ψ) / dot(ψ, ψ)
        if K == 4  # deliberately short projection on the square
            @test Eedge - eigmin(Symmetric(H)) > 0.3
            @test Ecount - Eedge > 0.1
        end

        # A row sum of H equals the boundary local energy in this trial state.
        rowsums = vec(sum(H, dims=2))
        function edge(c)
            x = 0
            for occupied in c[1].in_stat
                x = (x << 1) + occupied
            end
            return rowsums[x + 1]
        end
        data = zero_temperature_sse(lat, (; Ω, δ, ϵ), (; M=K, Niter, warmup),
                                     [counts, density, edge]; rng=Xoshiro(seed+1))
        @test size(data) == (Niter, 3)
        # Compare the raw mean to its exact target before taking the ratio.
        # This includes strings with m=0 and avoids per-sample division.
        m = data[:,1]
        compare_physics(m, K * a / (S - Ecount), 0.01, 0.15)
        @test S - K * a / (sum(m) / Niter) ≈ Ecount atol=(K == 4 ? 0.4 : 0.10)
        compare_physics(data[:,2], n, 0.004, 0.018)
        compare_physics(data[:,3], Eedge, 0.008, 0.08)
        if V == δ == 0
            @test Ecount ≈ -a
            @test any(m .< K)  # all segments flipping would trap m at K
        end
    end
end

@testset "SSE against independent small systems" begin
    @testset "pure transverse field" begin
        check_physics(rydberg_chain_obc(2, 0.0), [(0,0), (1,0)],
                      0.0, 2.0, 0.0, 0.01, 0.5, 8, 41)
    end
    @testset "interacting chain" begin
        check_physics(rydberg_chain_obc(3, 2.0), [(0,0), (1,0), (2,0)],
                      2.0, 2.0, 0.8, 0.1, 0.7, 40, 43)
    end
    @testset "square, negative detuning" begin
        check_physics(rydberg_square_obc(2, 2, 1.2), [(0,0), (1,0), (0,1), (1,1)],
                      1.2, 1.5, -0.65, 0.05, 0.65, 4, 45)
    end
end
